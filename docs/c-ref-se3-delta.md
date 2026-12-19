# C Reference: SE 2.10.04 → SE3 (3.00) semantic delta

Catalogue of every output-changing difference between the 2.10.04 C library
(`../swisseph` `HEAD`) and SE3 (`../swisseph3`, catalogued through `b092d62`, pulls classified through `25510ef`; later upstream
pulls are classified commit by commit in §12, and `tests/golden-data/oracle-commits.tsv` records
the commit each golden JSON was generated against). Comment-only, whitespace,
`#if 0`, TRACE, DLL/Windows, swetest/swevents, and the `sepl_*.c` data blobs are
excluded. Line numbers are SE3 unless marked "SE2". Attribution letters refer
to `swisseph3/doc/swephprg3.md` §29.3 items (a)–(n). Rows marked **stateful**
only change C's caches; check whether Rust needs anything before filing them.

Files with no semantic delta: `swejpl.c` (only a debug `printf` format),
`swehouse.h`, `swejpl.h`. The `adjust_for_tidacc()` rewrite and the Morrison
et al. 2020 Delta T polynomials from §29.3 (d) are **already in 2.10.04**
(SE2 `swephlib.c:3317–3335`, the `#if 0` branch is the old AA K8 formula), so
they are not deltas. `NODE_CALC_INTV` is 1e-4 in both versions; only
`NODE_CALC_INTV_MOSH` (0.1) is gone (D8, D53). `swi_aberr_light`,
`swi_deflect_light`, `swi_nutate`, `swi_bias` and the SE1 file-boundary rule
(`tsel < tfstart + 1`) are unchanged.

---

## 1. Pipeline: speeds, aberration, light-time (sweph.c)

### D1 — Light-time speed correction step `LT_SPEED_INTV`
- **Where:** `sweph.h:284` (new `LT_SPEED_INTV 0.001`); `app_pos_etc_plan` 2614, 2619, 2656; `app_pos_etc_plan_osc` 3516, 3521, 3553; `swe_calc_pctr` 8148, 8152, 8179.
- **Change:** the d(dt)/dt part of the apparent speed was computed from a back-extrapolation by a full day; now by 0.001 day, then rescaled.
  - SE2: `xxsp = xx - xx[3]`, `dx -= xobs - xobs[3]`, `xxsp = xx0 - xx - xxsp`
  - SE3: `xxsp = xx - LT_SPEED_INTV*xx[3]`, `dx -= xobs - LT_SPEED_INTV*xobs[3]`, `xxsp = (xx0 - xx - xxsp) / LT_SPEED_INTV`
- **Effect:** apparent (non-TRUEPOS) speeds of planets, asteroids, fictitious bodies, planet-centric bodies. ~1e-7–1e-6 deg/day (Mars ~3e-7 observed). Positions unchanged.
- **API:** `swe_calc[_ut]` + SPEED (no TRUEPOS), `swe_calc_pctr`.
- **Port:** `calc.rs` `lt_speed_intv`/`lt_speed_correction` in `apparent_planet`, `pctr_light_time`, `apparent_fictitious`, and the Moshier niter=0 form in `calc_planet` (SE3 has no Moshier; same step). Fictitious HELCTR uses the same step, with the D59 fix. `Se2Semantics::apparent_speeds` keeps SE2. Verified against SE3 C: every non-Moon, non-SPEED3 case of calc_sweph/calc_jpl/file_boundary, non-Moon pctr at 1e-12 (swisseph-rs/229).
- **Attribution:** UNDOCUMENTED.

### D2 — Aberration speed: perpendicular component only (`aberr_speed_acc`)
- **Where:** new `aberr_speed_acc` 3736–3749; called at 2791 (`app_pos_etc_plan`), 3608 (`_osc`), 4304 (`app_pos_etc_moon`).
- **Change:** SE2 `xx[3+i] += xobs[3+i] - xobs2[3+i]`. SE3 adds only the part of `dv = xobs[3..] - xobs2[3..]` perpendicular to the unit line of sight `u = xx/|xx|`: `xx[3+i] += dv[i] - (dv·u) u[i]`.
- **Effect:** distance speed only (a radial vector cannot change lon/lat speed); up to 1.8e-6 × distance per day. Angular speeds identical to FP noise.
- **API:** `swe_calc[_ut]` + SPEED, apparent, all bodies with light-time (incl. Moon, fictitious).
- **Port:** `calc.rs` `aberr_speed_term` (→ `aberr_speed_acc`) in `apparent_planet`, `apparent_moon`, `apparent_fictitious`, Moshier `calc_planet` (the Moshier Moon has no `xobs2` term). `swe_calc_pctr` keeps the whole `xxctr - xxctr2` in SE3 too. Moon verified with D4–D6 (swisseph-rs/230).
- **Attribution:** UNDOCUMENTED.

### D3 — Obliquity rate in ecliptic-of-date speeds (`ecl_speed_obliquity_rate`)
- **Where:** new `ecl_speed_obliquity_rate` 2825–2837; calls: `app_pos_rest` 2879–2880, `fixstar_calc_from_struct` 6742–6743, `swi_fixstar_calc_from_record` 7885–7886, `swe_calc_pctr` 8276–8277.
- **Change:** after rotating the equatorial speed vector to the ecliptic of date (and through nutation), add the rotation rate of the obliquity: `deps = (eps(teps+1) - eps(teps-1))/2` (mean, `swi_epsiln` with `iflag`), plus, if nutation is on, `(nut.nutlo[1] - nutv.nutlo[1]) / NUT_SPEED_INTV` (backward difference, nutv = nutation at t − 1e-4). Then `x[4] += deps*x[2]; x[5] -= deps*x[1]` (ecliptic cartesian). Skipped with SEFLG_J2000. Equatorial output (xreturn+18) is not touched.
- **Effect:** ecliptic-of-date lat speed (and lon speed at high latitude). Mean term ≤ 3.6e-7 deg/day; nutation term ≤ 0.04"/day ≈ 1.1e-5 deg/day. Explains most of Sun lat speed −5.74e-7 → −6.53e-6 at J2000 (with D13).
- **API:** `swe_calc[_ut]` + SPEED without J2000/EQUATORIAL (all bodies through `app_pos_rest`, incl. TRUEPOS, Sun, Moon, nodes via app_pos_rest), `swe_fixstar[2][_ut]`, `swe_calc_pctr`.
- **Attribution:** UNDOCUMENTED.
- **Note:** the nutation term depends on C's `swed.nutv` cache being exactly t − NUT_SPEED_INTV; stateless port computes nutation at t − 1e-4 directly.
- **Port:** `calc.rs` `ecl_obliquity_rate` (deps) + `add_ecl_obliquity_rate`, passed to `app_pos_rest[_split_eps]` as `eps_rate`: `precess_and_rest` (all planet/Sun/Moon/fictitious/HELCTR tails), `ecl_of_date_pipeline` (mean elements only: `intp_apsides` has its own tail without the rate, sweph.c:5750-5815; 229 added it there by mistake, removed in swisseph-rs/233), `pctr_pipeline` (teps = retarded t, C's last `swed.oec`), and `context.rs` `calc_fixstar_inner` step 14. `nod_aps` has its own tail (swecl.c) and gets none. Verified in fixstar_dist_speed (528 date-frame cases incl. Polaris) and the suites listed under D1 (swisseph-rs/229).

### D4 — Moon light-time: second pass with barycentric observer distance
- **Where:** `app_pos_etc_moon` 4198–4258.
- **Change:** SE2: one pass, `dt = |xxm|/c` (geocentric/topocentric Moon at teval). SE3: loop `ilt = 0..1`; pass 0 as before; pass 1 `dt = |xx(t-dt0) - xobs(teval)|/c` where both are barycentric, then refetch Moon/Earth at `t = teval - dt`.
- **Effect:** Moon apparent positions shift up to ~2 mas (Earth's barycentric motion during dt projects onto the line of sight; observed 0.86 mas at JD 2451545 J2000 NONUT). Speeds follow.
- **API:** `swe_calc[_ut]` SE_MOON apparent (all frames), everything consuming the apparent Moon (eclipses, rise/set, pheno, nod_aps osculating).
- **Port (D4–D6):** `calc.rs` `moon_light_time`, called by `apparent_moon` for every centre (geo/topo, HELCTR with `xobs` = Sun, BARYCTR with `xobs` = 0); D5 for `calc_pctr` in `context.rs` (body Moon only, not centre). `Se2Semantics::moon_light_time` keeps SE2. Not applied to the Moshier stand-in for a missing Moon file (linear extrapolation, exact in dt) nor to Moshier `calc_moon` (no SE3 counterpart). Verified against SE3 C: jpl_moon_edge, calc_helctr and pctr files halves, helctr_aberr Moon rows; non-SPEED3 cases of calc_sweph/calc_jpl/file_boundary/fixstar_aya_boundary (swisseph-rs/230).
- **Attribution:** UNDOCUMENTED.

### D5 — Moon light-time: correct for rounding of `t = teval - dt`
- **Where:** `app_pos_etc_moon` 4239–4248 (each pass); `swe_calc_pctr` 8183–8189 (ipl == SE_MOON only).
- **Change:** after evaluating at the rounded `t`, `xx[i] -= ((t - teval) + dt) * (moon.x[3+i] + earth.x[3+i])` (pctr: `((t - tjd) + dt) * xx[3+i]`).
- **Effect:** ≤ 0.3 mas Moon position.
- **API:** as D4; `swe_calc_pctr` with ipl Moon.
- **Attribution:** UNDOCUMENTED.

### D6 — Moon apparent speed: factor `1 - d(dt)/dt`
- **Where:** `app_pos_etc_moon` 4265–4281.
- **Change:** with SPEED, `r = xx - xobs`, `rv = r̂·(xx' - xobs')`, `vr = r̂·xx'`, `dtdot = rv / (c_AU/day + vr)`; `xx[3..5] *= 1 - dtdot` (before subtracting the observer).
- **Effect:** Moon apparent speed relative change ~3e-6 → ≤ ~4e-5 deg/day lon speed.
- **API:** `swe_calc[_ut]` SE_MOON + SPEED apparent.
- **Attribution:** UNDOCUMENTED.

### D7 — Heliocentric aberration (Sun's barycentric velocity)
- **Where:** `plaus_iflag` 6190–6206; `app_pos_etc_plan` 2585–2591 (xobs = bary Sun), 2702–2712 (JPL: fetch bary Sun at t for SPEED), 2741–2745 (xobs2 = xsun); `app_pos_etc_sun` 4087–4093 (heliocentric Earth: `swi_aberr_light(xx, psdp->x)`); `app_pos_etc_moon` (xobs/xobs2 = bary Sun; aberration branch 4292–4305).
- **Change:** SE2 forced `NOABERR|NOGDEFL` for HELCTR/BARYCTR. SE3 forces only NOGDEFL; NOABERR stays off for HELCTR when ipl ∈ {Moon, Mercury–Pluto, Earth, Chiron–Vesta, > SE_AST_OFFSET}. Observer for aberration = barycentric Sun (position + velocity); speed term via D2 with Sun velocity at t vs t−dt. Light-time unchanged. Not for Sun, nodes/apsides, fictitious. Planetary moons (9xxx) and COB ids DO get it, despite the plaus_iflag comment: `swe_calc` maps them to the parent planet + CENTER_BODY (437-440) before `swecalc` calls `plaus_iflag` (609). Verified against C in `tests/golden/helctr_aberr.rs` (swisseph-rs/223). `swe_calc_pctr` passes `ipl` to plaus_iflag (8113), so pctr+HELCTR keeps aberration too.
- **Effect:** heliocentric apparent positions ≤ ~0.01" (≈3e-6 deg). Returned iflag no longer contains SEFLG_NOABERR for these bodies.
- **API:** `swe_calc[_ut]` + SEFLG_HELCTR (without TRUEPOS/NOABERR); return flags.
- **Attribution:** (f).

### D8 — SEFLG_SPEED3 path
- **Where:** `swecalc_1` 496 and 509–512; `calc_speed` 6086–6098.
- **Change:** (1) TrueNode/OscuApogee step `NODE_CALC_INTV_MOSH` (0.1) → `NODE_CALC_INTV` (1e-4). (2) divisor `dt` → `((tjd+dt) - (tjd-dt))/2` (the step actually representable). (3) `calc_speed`: SE2 `a = (x2+x0)/2 - x1; v = (2a + b)/dt` (derivative at x2); SE3 `v = b/dt` (central difference at x1), `b = (x2 - x0)/2`.
- **Effect:** SPEED3 speeds only. (3) up to 1.3e-3 deg/day topocentric Moon; (2) ≤ 9e-6 relative for Moon (≈1e-4 deg/day), ≤ 5e-6 relative for planets.
- **API:** `swe_calc[_ut]` + SEFLG_SPEED3.
- **Port:** `calc.rs` `speed3_interval` (node step) and `calc_speed_3point` (central difference over the representable half step), called from `context.rs` `calc_speed3`; `Se2Semantics::speed3` keeps SE2 for the se2 Moshier suites. The Moshier SPEED3 node step follows SE3 too. Verified: calc_sweph, calc_jpl, file_boundary, fixstar_aya_boundary pass against SE3 (swisseph-rs/231).
- **Attribution:** UNDOCUMENTED.

### D9 — Topocentric observer on the true pole / apparent sidereal time
- **Where:** `swi_get_observer` 7377–7385 and 7427–7438.
- **Change:** callers always pass SEFLG_NONUT, so SE2 used mean obliquity and `nut = 0` (mean sidereal time, mean equator). SE3: `epsm = swi_epsiln(tjd)`, `swi_nutation(tjd, iflag & ~NONUT)`, `eps = epsm + deps`, `nut = dpsi` always; `sidt = swe_sidtime0(tjd_ut, eps, nut)` (apparent); after building xobs (pos+speed), rotate true equator → mean equator of date by `R_x(eps)`, `R_z(nut)`, `R_x(-epsm)` (explicit 3-step, both pos and speed). SE2's `swi_coortrf2(-snut)`+`swi_nutate(backward)` path is gone.
- **Effect:** observer misplaced by up to the nutation (9") in SE2 → topocentric Moon up to 0.16", planets far less; all topo speeds.
- **API:** everything with SEFLG_TOPOCTR (`swe_calc`, `swe_fixstar*` topo, eclipses/occultations local, `swe_pheno` topo, rise/set via topo calc, heliacal).
- **Port:** `topocentric.rs` `get_observer` (nutation with `flags - NONUT`, `true_to_mean_equator` as C's three explicit rotations); `Se2Semantics::topo_observer` keeps SE2 (also D10). Verified against SE3 C: asteroid, plmoon, azalt, heliacal_internals, calc_topo/heliacal/pheno files halves, incl. TOPOCTR SPEED (swisseph-rs/232).
- **Attribution:** UNDOCUMENTED.

### D10 — Topocentric observer: frame bias
- **Where:** `swi_get_observer` 7444–7448.
- **Change:** new `if (!(iflag & SEFLG_ICRS) && swi_get_denum(SEI_EARTH, iflag) >= 403) swi_bias(xobs, tjd, iflag|SEFLG_SPEED, TRUE)` after precessing to J2000 (SE2 neglected bias).
- **Effect:** ≤ 0.7 m observer; topocentric Moon ≤ 0.4 mas.
- **API:** as D9.
- **Port:** `get_observer` ends with `frame_bias(J2000ToGcrs, flags | SPEED)` unless ICRS; the denum ≥ 403 gate comes from the caller's `models` (`bias::models_for_denum`). swisseph-rs/232.
- **Attribution:** UNDOCUMENTED.

### D11 — Earth ellipsoid WGS84
- **Where:** `sweph.h:268–269`; used by `swi_get_observer` 7362–7363.
- **Change:** `EARTH_RADIUS` 6378136.6 → 6378137.0; `EARTH_OBLATENESS` 1/298.25642 → 1/298.257223563.
- **Effect:** observer 0.40–0.46 m farther from the centre; topocentric Moon ~0.2 mas. Also feeds D36 (eclipses) and D47 (heliacal uses its own constant). Also `swe_pheno` Moon horizontal parallax and magnitude (6.3e-8 relative, magnitude 1.4e-7) and the `swe_refrac_extended` dip of the horizon.
- **API:** as D9.
- **Port:** `constants::EARTH_RADIUS`/`EARTH_OBLATENESS` are WGS84; `Se2Semantics::earth_radius()`/`earth_oblateness()` return the SE2 values under `earth_ellipsoid` (observer, `pheno`, `eclipse_where` flattening). `azalt::calc_dip` uses the WGS84 constant unconditionally (no config; azalt and riseset suites pass). swisseph-rs/232.
- **Attribution:** UNDOCUMENTED (mentioned in docs, not in §29.3).

---

## 2. Precession / nutation (swephlib.c, sweph.c)

### D12 — New default precession `SEMOD_PREC_VONDRAK_OWEN` (12)
- **Where:** `swephexp.h` `SEMOD_NPREC 12`, `SEMOD_PREC_VONDRAK_OWEN 12`, `SEMOD_PREC_DEFAULT[_SHORT] = 12`; `sweph.h:73–74` `J0000 = 1721059.5`, `J4000 = 3182029.5`; `swi_epsiln` 976–1015 (+ helpers `epsiln_vondrak_2011` 883, `blend_weight` 888–894, `jplhora_dofs` 896–915); `swi_precess` 1419–1453; `set_astro_models` `AMODELS_SE_3_00 "6,12,12,4,3,0,0,4"` 4374, 4406–4407; name string 4502.
- **Change:** model 12 = Owen 1990 for `J <= J0000 - 73050` or `J > J4000 + 73050`; Vondrák 2011 for `J0000 < J <= J4000`; in the two 200-yr bands a linear blend `w = (J-J1)/(J2-J1)`, bands `[J0000-73050, J0000]` and `[J4000, J4000+73050]`: for J < J2000 `(1-w)*Owen + w*Vondrák`, else `(1-w)*Vondrák + w*Owen`. Obliquity: blend of `epsiln_owen_1986*DEGTORAD` and Vondrák eps; JPLHOR_APPROX eps offset applied after the blend. Precession: blend of the two rotated vectors R1 (Owen) and R2 (Vondrák), not of the angles. Model 9 (VONDRAK_2011) still selectable and identical to SE2.
- **Effect:** none for 0 < year ≤ 4000. Outside: ecliptic longitude up to 237" (−12000), −1.9" (−1000), 12" (+5000) (table in §29.3 (b)); also obliquity → houses, sidereal time long-term branch (sidtime at JD 625000.5 ~8e-11 h observed), ayanamsa.
- **API:** every non-J2000 position, `swe_houses*`, `swe_sidtime*`, `swe_get_ayanamsa*`, `swe_set_astro_models` ("SE3.00").
- **Attribution:** (b).

### D13 — `swi_precess_speed` rewritten (numerical rotation rate)
- **Where:** `swephlib.c` 1456–1483 (moved from SE2 `sweph.c:3794–3828`).
- **Change:** SE2: rotate speed with `swi_precess`, then in ecliptic-of-date polar coords add the precession-in-longitude rate only (`ldp_peps(t+1) - ldp_peps(t)` for model 9, else Montenbruck `50.290966+0.0222226T` "/yr), back to equatorial with `swed.oec`/`oec2000`. SE3: rotate speed with `swi_precess(xx+3, t, dir)`; take the already-precessed position back (`x0 = precess(xx, back)`), then `xx[3+i] += (precess(x0, t+1, dir) - precess(x0, t-1, dir))[i] / 2`.
- **Effect:** includes the motion of the ecliptic and fits any model (incl. D12 blend); speeds in date frames change ≤ ~4e-7 deg/day (latitude speed mostly). Also used by `swi_get_observer`, nodes, nod_aps, pctr, fixed stars.
- **API:** all SPEED outputs not in J2000 frame.
- **Port:** `calc.rs` `precess_speed` (SE3 form) / `precess_speed_se2` under `Se2Semantics::apparent_speeds`; every caller threads the switch (pipeline, mean/osc elements, pctr, fixed stars, `nod_aps`, topocentric observer). swisseph-rs/229.
- **Attribution:** UNDOCUMENTED.

### D14 — `swi_approx_jplhor` end-of-table branch (SE3 bug)
- **Where:** `swi_approx_jplhor` 2224–2230.
- **Change:** SE2 `else if (t >= NDCOR_RA_JPL - 1) dofs = dcor_ra_jpl[50]`. SE3 `else if (t >= NDCOR_RA_JPL)`, so for 50 ≤ t < 51 (≈2012–2013) it interpolates with `dcor_ra_jpl[51]` — out of bounds (array has 51 entries). Undefined behaviour.
- **Effect:** SEFLG_JPLHOR_APPROX RA offset in 2012–2013 only; garbage-dependent.
- **API:** `swe_calc` + JPLEPH + JPLHOR_APPROX.
- **Attribution:** UNDOCUMENTED. **Do not port**; keep SE2 behaviour and exclude that window from golden comparison.

### D15 — Cache invalidation on JPLHOR flag / model change (stateful)
- **Where:** `swi_check_ecliptic` 6104–6111, `swi_check_nutation` 6135–6141 (`hor_save`); `swe_set_interpolate_nut` 3730–3734; `swe_set_astro_models` 4443–4450.
- **Change:** obliquity/nutation caches reset when `iflag & (JPLHOR|JPLHOR_APPROX)` differs from the previous call or models change.
- **Effect:** removes the C-only obliquity/nutation leak from a prior JPLHOR `swe_calc` into `swe_nod_aps` (stateless tolerance #4, `nod_aps_after_calc`, swisseph-rs/207, /209). Against SE3 golden data the emulation should go.
- **Port:** `nodaps::nod_aps` ignores `prior_calc_flags` unless `Se2Semantics::nodes_apsides`; `nod_aps_after_calc` is `#[doc(hidden)]`, equal to `nod_aps` under SE3, and swetest calls `nod_aps`. Verified: `nodes_se3` `after_calc` (JPL, JPLHOR/JPLHOR_APPROX ± SPEED, 1950/2000; swisseph-rs/233).
- **API:** `swe_nod_aps[_ut]` after `swe_calc` with JPLHOR*.
- **Attribution:** UNDOCUMENTED.

### D16 — `swe_set_astro_models` tidal-acceleration reset (stateful)
- **Where:** `swe_set_astro_models` 4377–4391, 4440–4441.
- **Change:** a tid_acc set by a pre-2.00 model string is reset to automatic on the next call; "SE3.00"/"" selects `AMODELS_SE_3_00`.
- **Effect:** stateful only; check Rust `EphemerisConfig` mapping for version strings ≥ 3.00.
- **API:** `swe_set_astro_models`.
- **Attribution:** UNDOCUMENTED.

### D17 — `SE_SIDBIT_PREC_ORIG` restore (stateful)
- **Where:** `swe_set_sid_mode` 2987–2999; `swe_close` 1208.
- **Change:** models replaced by PREC_ORIG are restored by the next `swe_set_sid_mode` without the bit (SE2 kept them for the process).
- **Effect:** stateful only; Rust already per-config — verify, no task if so.
- **Attribution:** UNDOCUMENTED.

---

## 3. Delta T / time (swephlib.c, swedate.c, sweph.c)

### D18 — Delta T table end and recent values
- **Where:** `swephlib.c` 2446 `TABEND 2033 → 2027`; `dt[]` 2510–2514.
- **Change:** 2023.0 `69.2093 → 69.2039` (data correction); 2026.0 `69.05 → 69.1099`; 2027.0 `69.14 → 69.3067` (IERS Bulletin A); predicted 2028–2033 rows removed; after 2027 the existing polynomial transition takes over.
- **Effect:** ΔT up to +0.19 s 2027–2029, −0.28…−0.01 s 2031–2132, ~5e-3 s around 2023. Feeds every `_ut` function; e.g. `swe_time_equ`/`swe_lat_to_lmt` ~8e-9 day at JD 2488069.5.
- **API:** `swe_deltat[_ex]` and all `*_ut`.
- **Port:** `deltat::data::DT` (408 entries, 1620–2027); SE2's table is `DT_SE2` behind `Se2Semantics::deltat_table_2033` (set by `se2_config()`); `DeltaTTable::parse` overlays a file on either base, with room for 100 more years. Verified in `tests/golden/deltat_se3.rs` (`gen_deltat_se3.c`, se3): all six models, 2015–2040 every 0.1 yr and 2040–2200 yearly, bit-exact; the deltat files half and sidereal_time flipped to se3 (swisseph-rs/226).
- **Attribution:** (j) (+ UNDOCUMENTED 2023 value).

### D19 — `swe_deltat.txt` found before the ephemeris path is set
- **Where:** `init_dt` 3233–3248; `swi_choose_ephe_path` (sweph.c 1286–1304, factored out of `swe_set_ephe_path`).
- **Change:** if `!ephe_path_is_set`, search in the path `swe_set_ephe_path(NULL)` would choose (env SE_EPHE_PATH, then default).
- **Effect:** only with a user `swe_deltat.txt`.
- **Port:** not applicable. The port reads the file once in `Ephemeris::new` from `EphemerisConfig::ephe_path`, so there is no call order that skips it, and it never reads the `SE_EPHE_PATH` environment variable (swisseph-rs/226).
- **Attribution:** (k).

### D20 — ΔT tidal acceleration selection
- **Where:** `calc_deltat` 2584–2585; `swi_get_tid_acc` 3359–3393 (SE2 MOSEPH branch → DE404 removed).
- **Change:** denum taken from the SWIEPH file also when `epheflag == 0`; `SEFLG_MOSEPH` no longer selects `SE_TIDAL_DE404` (it now equals SWIEPH).
- **Effect:** `swe_deltat_ex(t, 0|MOSEPH)` uses DE441 tid acc instead of DE404/default: seconds at −3000, ~0 after 1955.
- **API:** `swe_deltat_ex`, `swe_calc_ut` etc. with MOSEPH.
- **Port:** no change. The port has no ephemeris-flag argument for ΔT: a Swiss/JPL `Ephemeris` takes the tid acc from its Moon/JPL file's DE number at construction (C's SWIEPH branch), so the epheflag-0 case does not exist. The Moshier source keeps 2.10.04's DE404 (SE3 has no Moshier; the Moshier path stays SE2, `gen_deltat` Moshier half). Verified: `tests/golden/deltat_se3.rs::golden_deltat_tidacc_se3`, `swe_deltat_ex(t, 0|SWIEPH)` −3000..1900, cold and with files open, all DE441 and bit-exact against a Swiss `Ephemeris` (swisseph-rs/238).
- **Attribution:** UNDOCUMENTED (MOSEPH part follows (a)).

### D21 — `swe_calc_ut` flag handling
- **Where:** `swe_calc_ut` 571–580.
- **Change:** no `plaus_iflag(iflag, ipl, tjd_ut)` pre-call (swe_calc still runs it with tjd_et); ΔT via `swe_deltat_ex(tjd_ut, epheflag)`.
- **Effect:** none on values except date-dependent `plaus_iflag` checks now evaluated at TT instead of UT (≤ ΔT shift of JPLHOR cut-offs).
- **Attribution:** UNDOCUMENTED. Probably no task.

### D22 — Leap-second file removed
- **Where:** `swedate.c` SE2 `init_leapsec` removed; `swe_utc_to_jd` 366, `swe_jdet_to_utc` 448 use `NLEAP_SECONDS`.
- **Change:** `seleapsec.txt` no longer read.
- **Effect:** only if such a file existed.
- **Port:** `EphemerisConfig::extra_leap_seconds`/`leap_seconds_file` removed; `Ephemeris::leap_seconds()` is `date::LEAP_SECONDS` (27 entries, last 2016-12-31). `tests/golden/deltat_se3.rs`: `utc_to_jd`, `jdet_to_utc`, `jdut1_to_utc` at the 1972 and 2016 leap seconds, a rejected :60 and dates up to 2026 match SE3 bit-for-bit. The post-table UT1 switch is D23, swisseph-rs/238 (swisseph-rs/226).
- **Attribution:** (e).

### D23 — UTC after the last leap second is TAI − 37 s (no UT1 switch)
- **Where:** `swe_utc_to_jd` (SE2 426–437 removed), `swe_jdet_to_utc` (SE2 547–562 removed); `swe_jdut1_to_utc` via jdet.
- **Change:** SE2 treated input/output as UT1 when `ΔT − nleap − 32.184 ≥ 1 s` (future dates); SE3 always applies the table (37 s).
- **Effect:** for dates where ΔT ≥ 70.184 s: SE2 vs SE3 differ by `ΔT − 69.184 s` (grows to minutes after ~2100). Round trip now consistent.
- **Port:** the fallbacks in `date::utc_to_jd`/`jdet_to_utc` run only when `DeltaT::utc_ut1_after_table()` is true (`Ephemeris` returns `Se2Semantics::utc_ut1_after_table`; default false). `deltat_se3` covers 2030–2200 both directions plus a rejected 2100 :60, bit-exact; with the switch on they fail by ~2 s at 2035 (swisseph-rs/238).
- **API:** `swe_utc_to_jd`, `swe_jdet_to_utc`, `swe_jdut1_to_utc`.
- **Attribution:** UNDOCUMENTED (rationale = (e)).

---

## 4. Nodes / apsides / mean elements (swemmoon.c, sweph.c, swecl.c)

### D24 — Mean node / mean apogee corrections: DE-dependent tables
- **Where:** `swemmoon.c` tables `mean_node_corr_de441` 575, `mean_node_corr_de431` 616, `mean_apsis_corr_de441` 663, `mean_apsis_corr_de431` 707; `corr_mean_node(J, iflag)` 1081–1111; `corr_mean_apog(J, iflag)` 1153–1185; `swi_mean_node/apog(J, iflag, …)` 1118, 1193; `swi_mean_lunar_elements(tjd, iflag, …)` 1352; callers `swecalc` 819–862 (pass `epheflag`), `swe_nod_aps` 5152.
- **Change:** SE2: one table (DE431-derived, zeros for 0–3000 CE), grid `J0 = -3063616.5` (1 Jan −13100 greg), `dayscty = 36524.25`, always applied in [JPL_DE431_START, END]. SE3: `denum = swi_get_denum(SEI_MOON, iflag)`; `denum < 430 → 0`; returns 0 for `2086307.5 < J < 2816807.5` (1000–3000 jul); grid `J0 = -3063717.5` (−13100 jul), `dayscty = 36525`; table DE441 (denum ≥ 440) or new DE431 (430–439, values differ from SE2's); at the band edges `dcor1 = 0` if `J0+(i+1)*cty == T1`, `dcor0 = 0` if `J0+i*cty == T2`; linear interpolation as before.
- **Effect:** 0 for 1000–3000 CE; 0–1000 CE now nonzero (≤ ~1e-3 deg node); remote epochs up to ~1.5 deg (node), several deg (apogee). DE < 430 files: correction removed entirely.
- **API:** `swe_calc` SE_MEAN_NODE / SE_MEAN_APOG (+ speed via MEAN_NODE_SPEED_INTV), `swe_nod_aps` Moon mean, anything using `swi_mean_lunar_elements`.
- **Port:** `moshier::moon::MeanElementCorr` (`Se2` / `Uncorrected` / `De431` / `De441`, tables in `moon_tables.rs`), chosen by `Ephemeris::mean_element_corr` via `Ephemeris::denum_for_source` (shared with the frame-bias gate `models_for_source`): the JPL file's DE number, else the first loaded planet file's, else `DE_NUMBER` (441; also Moshier, which SE3 does not have). C `swi_get_denum` (swisseph3 `sweph.c` 2466) reads only `fidat[SEI_FILE_PLANET].sweph_denum`, which depends on call history (whichever planet file the last call opened; `SE_DE_NUMBER` before any is open) and has no Moon-file fallback; Rust picks the loaded planet file's DE number deterministically, so a cold C call with DE431 files (gets 441) differs from Rust (De431). Identical whenever the loaded planet files share one DE number, as the shipped DE441 `.se3` set does (swisseph-rs/242). `Se2Semantics::nodes_apsides` selects `Se2`. SE3's `mean_apsis_corr_de441` has 305 entries with an out-of-sequence 8.60886055 at index 300; ported verbatim. Verified: `nodes_se3` `calc` and Moon `nodaps`, Swiss and JPL, -7450..15000 incl. both band edges (swisseph-rs/233).
- **Attribution:** (a).

### D25 — `swe_nod_aps` mean perihelion latitude speed
- **Where:** `swe_nod_aps` 5195.
- **Change:** new `xpe[4] -= xpe[1]` after `xpe[3] = degnorm(xpe[3] - xpe[0])`. SE2 returned the aux latitude (a position at t+1 cty step) as latitude speed.
- **Effect:** mean perihelion/aphelion latitude speed wrong by roughly the latitude itself (degrees/day scale) in SE2.
- **API:** `swe_nod_aps[_ut]` SE_NODBIT_MEAN (or method 0), planets and Moon, SPEED.
- **Port:** `nodaps::mean_branch`, under `!Se2Semantics::nodes_apsides`. Verified: nodaps files half, `nodes_se3` (swisseph-rs/233).
- **Attribution:** UNDOCUMENTED.

### D26 — `swe_nod_aps`: obliquity of date with SEFLG_J2000
- **Where:** `swe_nod_aps` 5447–5451.
- **Change:** ecliptic-of-date → equator uses `swed.oec` (obliquity at tjd) always; SE2 used `oe` = `oec2000` when SEFLG_J2000.
- **Effect:** J2000 output latitudes off by `(eps(t) − eps(J2000))·sin(lon)` ≈ 0.47"/yr from 2000.
- **API:** `swe_nod_aps[_ut]` + SEFLG_J2000 (mean and osculating).
- **Port:** `oe_equ` in `nodaps::transform_nodaps_output`. Verified: `nodes_se3` J2000 rows (swisseph-rs/233).
- **Attribution:** UNDOCUMENTED.

### D27 — `swe_nod_aps` osculating: no double frame bias
- **Where:** `swe_nod_aps` 5283–5285.
- **Change:** `swi_plan_for_osc_elem(iflg0 | SEFLG_ICRS, t, xpos[i])` (xpos already J2000 from swe_calc).
- **Effect:** 0.01–0.02" osculating nodes/apsides.
- **API:** `swe_nod_aps[_ut]` SE_NODBIT_OSCU*/FOPOINT.
- **Port:** `nodaps::osculating_branch` skips its `frame_bias` call. Verified: nodaps files half (swisseph-rs/233).
- **Attribution:** UNDOCUMENTED.

### D28 — `swe_nod_aps`: NONUT for J2000 / SIDEREAL
- **Where:** `swe_nod_aps` 5114–5117.
- **Change:** `if (iflag & (SEFLG_J2000|SEFLG_SIDEREAL)) iflag |= SEFLG_NONUT` (as plaus_iflag).
- **Effect:** removes nutation (≤ 17") from those outputs where SE2 applied it.
- **API:** `swe_nod_aps[_ut]` + J2000 or SIDEREAL.
- **Port:** top of `nodaps::nod_aps`, before `iflg0`. Verified: `nodes_se3` (swisseph-rs/233). Both C versions subtract only the ayanamsa, not its rate, in the traditional sidereal branch (`swisseph-c-potential-bugs.md` §14); Rust now does the same (`apply_sidereal_with(.., false)`).
- **Attribution:** UNDOCUMENTED.

### D29 — True node / osculating apogee: equatorial speed obliquity rate
- **Where:** `lunar_osc_elem` 5603–5604; `equ_speed_obliquity_rate` 2839–2849.
- **Change:** after the equatorial cartesian (xreturn+18) is built, `x[4] -= deps*x[2]; x[5] += deps*x[1]` (deps as D3). Ecliptic output untouched.
- **Effect:** SE_TRUE_NODE / SE_OSCU_APOG EQUATORIAL speeds ≤ 1.1e-5 deg/day.
- **API:** `swe_calc` + EQUATORIAL + SPEED for those bodies.
- **Port:** `calc::osc_output_frame`, via `obliquity_rate` (the switch-free core of `ecl_obliquity_rate`). Verified: truenode files half, incl. ECL_T0/SSY_PLANE sidereal speeds built from xreturn+18 (swisseph-rs/233).
- **Attribution:** UNDOCUMENTED.

### D30 — Interpolated apsides light-time on x
- **Where:** `intp_apsides` 5733–5737.
- **Change:** `for (i = 1; i < 3; i++) xx[i] -= dt*xx[i+3]` → `for (i = 0; i <= 2; i++)`.
- **Effect:** SE_INTP_APOG/PERG apparent position, sub-mas–mas.
- **API:** `swe_calc` SE_INTP_APOG/SE_INTP_PERG without TRUEPOS.
- **Port:** `calc::calc_intp_apsis`. Verified: intp_apsides files half (swisseph-rs/233).
- **Attribution:** UNDOCUMENTED.

---

## 5. Eclipses, occultations, phenomena, rise/transit (swecl.c)

### D31 — `swi_vec_angle` (atan2) instead of `acos(dot_unit)`
- **Where:** `swephlib.c` 460–469 (`atan2(|x×y|, x·y)`); swecl.c 1051, 2216, 2229, 2287, 2316, 2342, 2370, 2584, 2647, 2676, 2704, 2732, 3259, 3849, 4052, 4070.
- **Effect:** angles near 0 lose 1e-8 rad steps; attributes ≤ 3.1e-7, times ≤ 4.7e-10 d in setest.
- **API:** `swe_sol_eclipse_how/when_loc`, `swe_lun_occult_when_loc`, `swe_lun_eclipse_how`, `swe_pheno[_ut]` attr[0], attr[2], attr[5].
- **Port:** `math::vec_angle`, called through `Se2Semantics::vec_angle` (switch `acos_angles` keeps SE2 for pinned suites) at every listed site plus `occult_when_loc` 2567 (the D38 loop; since swisseph-rs/234 the radii are subtracted only under `Se2Semantics::eclipses`): `eclipse_how`, `eclipse_when_loc` (incl. `topo_angular_separation`), `occult_when_loc`, `lun_eclipse_how`, `pheno_with_config`. Verified in `tests/golden/vec_angle.rs` (pheno) and by a se3 triage regen of eclipse/pheno (pass at existing tolerances except D34/D41/Moon). The global searches (SE2 swecl.c 1301, 1718, 3514) changed to other formulas in SE3 and are not D31 (swisseph-rs/225).
- **Attribution:** (h).

### D32 — Lunar umbra radius `MOON_UMBRA_FACTOR` (0.99916) for all umbral quantities
- **Where:** swecl.c 89; `eclipse_where` 716–719, 749, 758, 858 (`rmoon_u`, `dmoon_u` in `sinf1`, `d0`, `dcore`); `eclipse_how` 1044–1070 (`rsminusrm`, `attr[1] = rmoon_u/rsun`); `eclipse_when_loc` 2251–2268 (`rmoon23`, type test `dctrmin >= |rsun − rmoon23|`); `occult_when_loc` 2612–2631 (same, `dc[1] = |rsun − rmoon23| − dctrmin`).
- **Change:** SE2 applied 0.99916 only to 2nd/3rd local contacts; SE3 to core shadow, type, attr[1], and (by analogy) occultations.
- **Effect:** type/core-shadow diameter/attr[1] (~8e-4 relative), totality times; type flips near annular/total limits.
- **API:** `swe_sol_eclipse_where/how/when_loc/when_glob`, `swe_lun_occult_where/when_loc/when_glob`.
- **Port:** `Se2Semantics::moon_umbra_factor` (`constants::MOON_UMBRA_FACTOR`, 1.0 under `Se2Semantics::eclipses`): `eclipse_where` `rmoon_u`/`dmoon_u` in `sinf1`, `d0`, `dcore[0]`; `eclipse_how` `rsminusrm` and `diameter_ratio`; `eclipse_when_loc`/`occult_when_loc` `rmoon23` for the type and `dc[1]`, and the contacts 2/3 test `dctrmin >= |rsun - rmoon23|` (SE2 `>`). Verified: eclipse files half (Swiss, se3; every section of gen_eclipse.c plus sol_glob_ifltype, sol_at_max, occ_at_max; swisseph-rs/234).
- **Attribution:** UNDOCUMENTED.

### D33 — attr[8] NASA magnitude
- **Where:** `nasa_magnitude` 962–974; uses 590–593 (`swe_sol_eclipse_where`), 940–943 (`swe_sol_eclipse_how`), 1138 (`eclipse_how` partial), 2063–2066 (`swe_sol_eclipse_when_loc`).
- **Change:** `attr[8] = attr[0] / (1 + (1−f)/f · attr[1]/2)`, f = 0.99916, for partial and for non-central total/annular (SE_ECL_NONCENTRAL); central total/annular keep `attr[1]`.
- **Effect:** ≤ 5e-4 vs SE2 attr[8].
- **Port:** `eclipse::nasa_magnitude` in `eclipse_how` (partial), and `noncentral_nasa_magnitude` in `sol_eclipse_how`/`sol_eclipse_when_loc` when `eclipse_where` says NONCENTRAL. `sol_eclipse_where` returns no `attr`, so its line 593 has no Rust counterpart. Verified: eclipse files half (Swiss, se3; every section of gen_eclipse.c plus sol_glob_ifltype, sol_at_max, occ_at_max; swisseph-rs/234).
- **Attribution:** UNDOCUMENTED.

### D34 — `eclipse_where` geographic point on the ellipsoid
- **Where:** `eclipse_where` 808–841 (SE2 `iter_where` loop / `niter` removed, 705–709, 841–854).
- **Change:** SE2: second pass with latitude-dependent `earthobl` scale and latitude of the scaled point. SE3: scale z by 1/(1−f), intersect shadow axis with sphere `de` (or nearest point), rescale `xp[2] *= f1`, `lon = atan2(y,x)`, geodetic `lat = atan2(z, f1²·√(x²+y²))`.
- **Effect:** place up to 45 km; central-line begin/end up to 13 s, penumbra contacts up to 16 s; an occultation previously missed now found.
- **API:** `swe_sol_eclipse_where`, `swe_lun_occult_where`, `*_when_glob` (via where).
- **Port:** `eclipse::shadow_axis_on_ellipsoid`; `eclipse_where` makes one pass under SE3, two (`iter_where`) under `Se2Semantics::eclipses`. `dcore[0..1]` use the first-pass `xst` (z × (1-f)), as in C. Verified: eclipse files half (Swiss, se3; every section of gen_eclipse.c plus sol_glob_ifltype, sol_at_max, occ_at_max; swisseph-rs/234). Includes the Jupiter occultation of 2001-05-21 (`occ_at_max`).
- **Attribution:** UNDOCUMENTED.

### D35 — Earth radius in eclipse geometry
- **Where:** swecl.c 79 `DEARTH = 2·EARTH_RADIUS/AU` (was 2·6378140 m); 662 `de = EARTH_RADIUS/AUNIT`; 1202, 1596 `de = EARTH_RADIUS/1000`; flattening via D11.
- **Effect:** lunar-eclipse umbra/penumbra radii (`lun_eclipse_how` 3274–3286) ~5e-7 relative; solar where/glob tiny.
- **API:** `swe_lun_eclipse_how/when/when_loc`, `swe_sol_eclipse_*`, `swe_lun_occult_*`.
- **Port:** `Se2Semantics::eclipse_earth_radius` (`earth_radius()` = WGS84, or 6378140 m under `eclipses`): `eclipse_where` `de`, the glob searches' `de_km`, `lun_eclipse_how` `dearth`/`rearth`, and the SE2 `lun_eclipse_when` maximum. Public `constants::DEARTH`/`REARTH` are WGS84 now. Verified: eclipse files half (Swiss, se3; every section of gen_eclipse.c plus sol_glob_ifltype, sol_at_max, occ_at_max; swisseph-rs/234).
- **Attribution:** UNDOCUMENTED.

### D36 — Time of maximum: shadow-axis distance
- **Where:** `shadow_axis_dist2` 4112–4129 (`|xm × (xs−xm)|² / |xs−xm|²`); `swe_sol_eclipse_when_glob` 1294–1314; `swe_lun_occult_when_glob` 1710–1731 (drad no longer needed).
- **Change:** SE2 minimised `angle(sun,moon) − r_moon − r_sun` (apparent radii); SE3 minimises squared distance of geocentre from the shadow axis.
- **Effect:** tret[0] up to 5 s (solar), 6 s (occultation) vs SE2.
- **Port:** `eclipse::shadow_axis_dist2` in `sol_eclipse_when_glob` and `lun_occult_when_glob` (SE2 limb angle under `Se2Semantics::eclipses`). Verified: eclipse files half (Swiss, se3; every section of gen_eclipse.c plus sol_glob_ifltype, sol_at_max, occ_at_max; swisseph-rs/234).
- **Attribution:** UNDOCUMENTED.

### D37 — `ifltype` normalisation in global searches
- **Where:** `swe_sol_eclipse_when_glob` 1234–1252; `swe_lun_occult_when_glob` 1647–1663.
- **Change:** if no type bit: CENTRAL → TOTAL|ANNULAR|ANNULAR_TOTAL (occult: TOTAL, +ANNULAR* only for Sun); NONCENTRAL → TOTAL|ANNULAR|PARTIAL. If neither CENTRAL nor NONCENTRAL: add both when any of TOTAL/ANNULAR/ANNULAR_TOTAL (any combination, not just single), and NONCENTRAL when PARTIAL. SE2 only handled the single-type `==` cases (combinations found nothing; occult always added both).
- **Effect:** which eclipse is found for combined/partial masks; SE2 searched to ephemeris end in several cases.
- **Port:** `eclipse::normalize_glob_ifltype(ifltype, sun)`; both glob searches keep their SE2 blocks under `Se2Semantics::eclipses`. Verified: `sol_glob_ifltype` (CENTRAL, NONCENTRAL, TOTAL|ANNULAR, ANNULAR|NONCENTRAL, TOTAL|NONCENTRAL, PARTIAL, ANNULAR_TOTAL) and `occ_when_glob_ifltype` files cases (CENTRAL/NONCENTRAL alone and with TOTAL, Venus and Aldebaran) (swisseph-rs/234).
- **Attribution:** UNDOCUMENTED.

### D38 — `occult_when_loc` maximum by centre distance
- **Where:** `occult_when_loc` 2563–2567.
- **Change:** `dc[i] = angle(xs,xm)` (SE2 subtracted apparent radii).
- **Effect:** tret[0] ≤ 1.1 s.
- **API:** `swe_lun_occult_when_loc`.
- **Port:** `occult_when_loc` maximum loop: `vec_angle` only, the radii subtracted under `Se2Semantics::eclipses`. Verified: eclipse files half (Swiss, se3; every section of gen_eclipse.c plus sol_glob_ifltype, sol_at_max, occ_at_max; swisseph-rs/234).
- **Attribution:** UNDOCUMENTED.

### D39 — `eclipse_when_loc` clears sunrise/sunset slots
- **Where:** `eclipse_when_loc` 2408–2410.
- **Change:** `tret[5] = tret[6] = 0` before the rise/set check (SE2 left caller values).
- **API:** `swe_sol_eclipse_when_loc` tret[5], tret[6].
- **Port:** nothing to do: the stateless `eclipse_when_loc` starts every try from a zeroed `tret`. Verified: the `sol_when_loc` files half passes C `tret[5] = tret[6] = 1` (swisseph-rs/234).
- **Attribution:** UNDOCUMENTED.

### D40 — Lunar eclipse maximum criterion
- **Where:** `swe_lun_eclipse_when` 3459–3494.
- **Change:** `dc[i] = 1 + dot_unit(xa, xb)` (selenocentric Sun/Earth centres) instead of `acos(...) − r_earth − r_sun`.
- **Effect:** tret[0] ≤ 6 s.
- **API:** `swe_lun_eclipse_when[_loc]`.
- **Port:** `lun_eclipse_when` maximum loop: `1 + dot_prod_unit` (SE2 limb angle under `Se2Semantics::eclipses`). Verified: eclipse files half (Swiss, se3; every section of gen_eclipse.c plus sol_glob_ifltype, sol_at_max, occ_at_max; swisseph-rs/234).
- **Attribution:** UNDOCUMENTED.

### D41 — Saturn ring tilt in `swe_pheno` magnitude
- **Where:** `swe_pheno` 3961–3967.
- **Change:** `if (sinB*sinB2 < 0) sinB = 0; else sinB = |sin((asin B + asin B2)/2)|` (SE2 always the mean).
- **Effect:** Saturn magnitude ≤ 0.034 near ring-plane crossings.
- **API:** `swe_pheno[_ut]` attr[4] for Saturn.
- **Port:** `phenomena.rs` Saturn branch; SE2 mean under `Se2Semantics::saturn_ring_tilt`. Verified: pheno files half (se3) with three Swiss Saturn epochs between the Earth's and the Sun's ring-plane crossings (2009-Aug-25, 2025-Apr-15, 2025-May-4); `pheno::saturn_ring_tilt_discriminates` checks the SE2 switch misses all three (swisseph-rs/235).
- **Attribution:** UNDOCUMENTED.

### D42 — `swe_rise_trans` fast-method latitude limits
- **Where:** `swe_rise_trans` 4357 (and `get_sun_rad_plus_refr` comment 4181).
- **Change:** `|lat| <= 60 || (Sun && |lat| <= 65)` → `<= 56 || (Sun && <= 63)`; beyond, the slow method.
- **Effect:** rise/set times for 56–60° (63–65° Sun) up to 13 s; a missed moonset at 60°N.
- **API:** `swe_rise_trans[_true_hor]`.
- **Port:** `Ephemeris::rise_trans` eligibility; 60/65 under `Se2Semantics::rise_trans`. Verified: riseset `swiss` section (files half, se3; Sun/Moon/Jupiter/two stars at lat 47.37, 58, 64), `riseset::swiss` also checks the SE2 switch misses a lat-58 Moon case (swisseph-rs/235).
- **Attribution:** UNDOCUMENTED.

### D43 — Meridian transit iteration
- **Where:** `calc_mer_trans` 4683–4732.
- **Change:** iflag adds SEFLG_SPEED; step `t += mdd / (360.985647 − x[3])` (x[3] = RA speed) instead of `mdd / 361`; fixed stars now recomputed each iteration (`swe_fixstar(starname, te, …)`).
- **Effect:** Moon transits ≤ 0.8 s; Polaris ≤ 1.8 s.
- **API:** `swe_rise_trans` SE_CALC_MTRANS / SE_CALC_ITRANSIT.
- **Port:** `riseset.rs` `calc_mer_trans` (SPEED in iflag, RA-speed step, stars recomputed); SE2 under `Se2Semantics::rise_trans`. Verified with D42 (riseset `swiss` section incl. ,alfUMi and Sirius transits; the SE2 switch misses the ,alfUMi transits) (swisseph-rs/235).
- **Attribution:** UNDOCUMENTED.

---

## 6. Houses (swehouse.c)

### D44 — Horizon ('H') houses: east test for cusp 1
- **Where:** `CalcH` case 'H' 1502–1520.
- **Change:** SE2: only within polar circle (`|fi| >= 90 − ekl`, fi = transformed latitude) and `difdeg2n(ac, mc) < 0`: flip `ac`, `mc` and cusps 1–3, 10–12 by 180. SE3: `c1 = cusp[1]+180`, `ra = atan2(sin c1·cos e, cos c1)`, `ha = degnorm(th − 180 − ra)`; if `0 < ha < 180` flip cusps 1–3, 10–12; **`ac`/`mc` no longer flipped in this block** (the trailing `acmc < 0 → ac += 180` remains).
- **Effect:** at the equator cusps 1–3, 11, 12 (and 10) differ by 180° for half of all ARMC (e.g. armc 215.7, lat 0); polar latitudes: ascmc[1] (MC) may differ by 180° vs SE2.
- **API:** `swe_houses*` hsys 'H'. `swe_house_pos` 'H' is unchanged (identical in both versions; it rotates the body into horizontal coordinates and never reads the cusps).
- **Port:** `calc_h` `HouseSystem::Horizon`, unconditional (no se2-pinned suite has 'H' cusps). houses files half flipped to se3; great_circle 'H' rows (3 of 150) changed and match (swisseph-rs/236).
- **Attribution:** UNDOCUMENTED.

### D45 — Sidereal ECL_T0 / SSY_PLANE plane angle
- **Where:** `ecl_t0_frame` 532, `ssypl_frame` 688.
- **Change:** `dvpxe = swi_vec_angle(x, xvpx)` instead of `acos(dot_unit)`.
- **Port:** `houses::aux_frame` via `Se2Semantics::vec_angle`. `tests/golden/vec_angle.rs`: 768 ECL_T0/SSY_PLANE cases near the Lahiri t0 match SE3 bit-for-bit incl. speeds (swisseph-rs/225).
- **Effect:** cusps ≤ 0.0004" near t0.
- **API:** `swe_houses_ex*` with SE_SIDBIT_ECL_T0 / SE_SIDBIT_SSY_PLANE.
- **Attribution:** (m).

---

## 7. Heliacal (swehel.c)

### D46 — Earth radius `Ra`
- **Where:** swehel.c 119 `Ra 6378136.6 → 6378137.0`; used 961–962 (airmass/scale-height), 1107 (Moon magnitude).
- **Effect:** ~6e-8 relative in those terms; negligible but bit-changing. Topocentric inputs also via D9–D11.
- **API:** `swe_heliacal_ut`, `swe_heliacal_pheno_ut`, `swe_vis_limit_mag`.
- **Port:** `heliacal.rs` `RA = EARTH_RADIUS`, unconditional (the heliacal Moshier half stays within tolerance under se2). swisseph-rs/232.
- **Attribution:** UNDOCUMENTED.

---

## 8. Fixed stars (sweph.c)

### D47 — Distance speed from geometric radial velocity
- **Where:** `fixstar_calc_from_struct` 6681–6688 and 6777–6782; `swi_fixstar_calc_from_record` 7822–7829 and 7919–7924.
- **Change:** `rdot = x·v/|x|` taken from the geometric position before deflection/aberration; at the end `x[3+i] += (rdot − x·v/|x|)·x[i]/|x|` (replace radial velocity component, cartesian, before polar conversion).
- **Effect:** xx[5] only; SE2 noise up to 100 % of the value. Angular speeds unchanged.
- **Port:** `calc_fixstar_inner` (rdot after step 7, replaced in step 15b) for every backend incl. Moshier; `Se2Semantics::fixstar_numeric_dist_speed` keeps SE2 for pinned suites. Verified in `tests/golden/fixstar_dist_speed.rs` (swisseph-rs/224).
- **API:** `swe_fixstar[2][_ut]` + SPEED.
- **Attribution:** (g).

### D48 — `swe_fixstar` (record path) sidereal speed
- **Where:** `swi_fixstar_calc_from_record` 7911–7915.
- **Change:** `swi_get_ayanamsa_ex` → `swi_get_ayanamsa_with_speed`; `x[0] -= daya[0]`, **`x[3] -= daya[1]`** (SE2 left the tropical longitude speed). `swe_fixstar2` already did this in SE2.
- **Effect:** sidereal longitude speed −ayanamsa rate (~1.4e-4 deg/day).
- **API:** `swe_fixstar[_ut]` + SIDEREAL + SPEED (traditional sidereal mode).
- **Port:** nothing to change. The port has only `fixstar2`, whose `calc_fixstar_inner` step 15 already subtracted the ayanamsa speed. `tests/golden/fixstar_dist_speed.rs` now asserts sidereal angular speeds against SE3 `swe_fixstar2` (swisseph-rs/237).
- **Attribution:** (c).

### D49 — Built-in Galactic Centre record in ICRS
- **Where:** `get_builtin_star` 6925–6926.
- **Change:** epoch field `2000` → `ICRS` for "Gal. Center,SgrA*".
- **Effect:** 34 mas when the star comes from the built-in record (no `sefstars.txt` entry used).
- **API:** `swe_fixstar*` "SgrA*"/"Gal. Center", galactic-centre ayanamshas when built-in.
- **Port:** `stars::builtin_star`; `Se2Semantics::builtin_sgra_fk5` keeps epoch 2000. C and the port take the built-in before `sefstars.txt` for `",SgrA*"`, so it always applies. Verified by the fixstar and fixstar_ayanamsa files halves (galactic-centre modes 17, 30, 36, 40 on Swiss) and fixstar_dist_speed (swisseph-rs/237).
- **Attribution:** UNDOCUMENTED.

(Fixed-star ecliptic speeds also get D3.)

---

## 9. Utilities (swephlib.c)

### D50 — `swe_cs2degstr` rounds instead of truncating, wraps negatives
- **Where:** `swe_cs2degstr` 4082–4103.
- **Change:** SE2 `t = t/100 % (30*3600)` (truncate). SE3 `tr = floor((t+50)/100)` (floor division for negatives); if `tr` hits a multiple of 30° from below (`tr % 108000 == 0 && tr*100 > t`) fall back to `floor(t/100)` (no roll into the next sign); `t = tr mod 108000`, negatives wrapped into [0, 30°).
- **Effect:** 150 cs → SE2 `" 0°00'01"`, SE3 `" 0°00'02"`; 29°59'59.50 stays 29°59'59; −1° → 29°00'00 (SE2 garbage).
- **Port:** `format::cs2degstr` follows SE3 unconditionally (pure formatter, no config, no SE2 switch). `utilities` golden suite on se3 with negative inputs (swisseph-rs/238).
- **Attribution:** UNDOCUMENTED.

### D51 — `swe_cs2timestr` negative wrap
- **Where:** `swe_cs2timestr` 4022–4031.
- **Change:** `t += 50`, floor division by 100 for negatives, `t %= 86400`, `if t < 0: t += 86400` (SE2 `((t+50)/100) % 86400`, C truncation).
- **Effect:** only t < 0 (SE2 printed non-digits).
- **Port:** `format::cs2timestr` follows SE3 (`div_euclid`/`rem_euclid`), covered by `utilities` (swisseph-rs/238).
- **Attribution:** UNDOCUMENTED.

---

## 10. File handling / Moshier removal (sweph.c, sweph.h, swephexp.h, swemmoon.c)

### D52 — Moshier removed; `SEFLG_MOSEPH == SEFLG_SWIEPH`
- **Where:** `swephexp.h` 188; `SEFLG_EPHMASK` = JPL|SWIEPH everywhere; `swemplan.c`/`swi_moshmoon*` removed (swemmoon.c keeps only mean elements and `swi_intp_apsides` series).
- **Disappearing behaviour:** (1) explicit Moshier calcs (now SWIEPH, need files or built-ins); (2) every fallback to Moshier when a SWIEPH/JPL file is missing or beyond range (planets, Moon, sun-bary, lunar_osc_elem, asteroids `do_asteroid`, fictitious `do_fict_plan`, Moon light-time beyond JPL range) → ERR; (3) "barycentric Moshier not supported" error; (4) `niter = 0` light-time for Moshier and Moshier-speed recomputation in `app_pos_etc_plan`; (5) Moshier heliocentric (xobs = 0, no topo parallax) branches in fixstars/observer; (6) `NODE_CALC_INTV_MOSH` (0.1 d) for TrueNode/OscuApogee (stateless tolerance #3 becomes moot) and SPEED3 (D8); (7) `SE_TIDAL_MOSEPH`/DE404 tid acc (D20); (8) `swi_get_denum` 403 for MOSEPH; (9) `swe_nod_aps` MOSEPH branches (swecl 5413–5520: heliocentric/barycentric-Sun and `ellipse_is_bary` handling now always taken); (10) return flag never contains bit 4 (true for the `SEFLG_MOSEPH` symbol, which is 2 in SE3; a raw value 4 was returned as given until upstream 8dd922f, see D60).
- **API:** all with SEFLG_MOSEPH or without files.
- **Port (2):** every Moshier fallback arm in `context.rs` (`calc_inner`, `osc_moon_samples`, `jpl_earth_falls_back`) and `calc.rs` `sweplan_moon` (via `SwephProvider::moon_fallback`) is gated on `Se2Semantics::ephemeris_fallback`; off (SE3) the file error is returned. An unserved requested Swiss/JPL source (the `effective_config` clamp) errors through `check_source_served` in calc/calc_pctr/nod_aps/fixstar2; file-free bodies exempt. (1) not adopted: explicit Moshier stays a backend (swisseph-rs/239). `tests/golden/ephemeris_fallback_se3.rs` (swisseph-rs/248).
- **Attribution:** (a).

### D53 — No JPL → Swiss Eph fallback
- **Where:** `swecalc` Moon 677–679; `main_planet` 1519–1521; `main_planet_bary` 1583–1593; `lunar_osc_elem` 5407–5409.
- **Change:** JPL `NOT_AVAILABLE` (file missing) or `BEYOND_EPH_LIMITS` → ERR. SE2: NOT_AVAILABLE → retry SWIEPH ("trying Swiss Eph"), BEYOND → Moshier. Exception: barycentric Sun still falls back to SWIEPH (715–736).
- **API:** `swe_calc*` + SEFLG_JPLEPH without a usable JPL file/date.
- **Port:** same switch as D52; `check_source_served` keeps the barycentric Sun's Jpl → Swiss clamp (swisseph-rs/248).
- **Attribution:** UNDOCUMENTED.

### D54 — Built-in ephemeris 1200–2400 CE
- **Where:** sweph.c `swi_fopen_embedded` / `my_fmemopen` 2410–2464; open path 2096–2103, 2159–2166; `ephe_file_exists` 1139–1153 (sweph.c).
- **Change:** `sepl_12.se3`, `sepl_18.se3` compiled in; used when not on disk; count as "existing" for the previous-file rule.
- **Effect:** no-file calcs succeed in 1200–2400 instead of falling back to Moshier.
- **Attribution:** (a).

### D55 — File layout: `.se3` planet files carry Moon and main asteroids
- **Where:** `sweph.h` `SE1_FILE_SUFFIX`, SEI_FILE_MOON/MAIN_AST "no longer used"; `swi_gen_filename` (swephlib.c 3773–3841) (Moon/main asteroids → `sepl`, suffix `.se3` for sepl, `.se1` for asteroids/planetary moons); `ifno = SEI_FILE_PLANET` for Moon (682, 1641, 1748, 4230) and main asteroids (1004, 2538); `swe_set_ephe_path` 1328–1336 takes denum from the planet file; error naming 2226–2239.
- **Effect:** `.se1` sepl/semo/seas files are not read; data source becomes DE441 `.se3`.
- **Attribution:** (a).

### D56 — Ceres–Vesta date range and per-body coverage checks
- **Where:** `sweph.h` `MAINAST_START -1127891.5`, `MAINAST_END 4789096.5`; `swecalc` 1022–1030; `sweph()` 2256–2272 (body must be in the open file, else NOT_AVAILABLE); `get_new_segment` 4494–4505 (`tjd > pdp->tfend` → NOT_AVAILABLE).
- **Change:** Ceres/Pallas/Juno/Vesta error outside −7800..8400; a body missing from the file or ending before the file end errors instead of using stale constants.
- **API:** `swe_calc*` SE_CERES..SE_VESTA, asteroids.
- **Port:** range check in `calc_inner` (`MAINAST_START/END`), gated with `ephemeris_fallback` because 2.10.04's seas files run to 9000. The per-body checks were already the port's behaviour: `find_file_for_jd` requires the body in the file and `jd` within its `tfstart..tfend`, and `evaluate_body` errors outside it; no stale constants exist in the stateless port (swisseph-rs/248).
- **Attribution:** (a) (range), UNDOCUMENTED (checks).

### D57 — Read error closes everything (stateful)
- **Where:** `read_const` / `sweph` error paths 4626, 5017.
- **Change:** `fclose(fptr); free_planets()` → `swe_close()`.
- **Attribution:** UNDOCUMENTED. Probably no Rust task.

### D58 — Default ephemeris path
- **Where:** `swephexp.h` 405 `".:/home/ephe/" → ".:/home/ephe/:ephe/"`; `#if MSDOS` → `#ifdef _WIN32`.
- **Effect:** extra search dir when no path set.
- **Attribution:** UNDOCUMENTED.

### D59 — Fictitious HELCTR light-time speed: mixed distances, amplified by D1 (SE3 bug, fixed upstream)
- **Where:** `app_pos_etc_plan_osc` 3516–3553 (2.10.04: 3683–3720); fixed in `../swisseph3` 62c91c7 (se3work e117c89, "heliocentric speed of the fictitious bodies consistent with the position"), now 3585–3605.
- **Change:** before the fix the t−ε pass skipped `xobs` for HELCTR (barycentric distance) while the pass at t subtracts `xobs` = Sun (heliocentric distance). 2.10.04 has the same mismatch, but D1 divides the resulting `xxsp` error by 0.001 d instead of 1 d, so it grew 1000×. The fix subtracts `xobs` in the t−ε pass too unless BARYCTR. `app_pos_etc_plan` (planets) uses one distance in both passes and was never affected.
- **Effect:** fictitious bodies with HELCTR|SPEED, speeds only. Bug: Vulcan lon speed 19.221 °/d at J2000 (fixed and TRUEPOS: 19.947), White Moon ~7e-3, Uranians ~1e-4 °/d. 2.10.04 (1-day step) differs from the fixed value by up to 1e-3 °/d (Vulcan). Found by the swisseph-rs/240 split (fictitious Swiss half), not by the source diff.
- **API:** `swe_calc[_ut]` SE_FICT_OFFSET.. + HELCTR + SPEED (no TRUEPOS).
- **Port:** `calc.rs` `apparent_fictitious` uses the observer of the pass at t in the t−ε pass unless BARYCTR. `Se2Semantics::apparent_speeds` keeps the 2.10.04 geocentric-only gate, so Moshier HELCTR rows still match the se2 oracle. Verified: the fictitious files half (se3, the fixed C) matches in full; reverting the gate reproduces exactly the old SE3 values (48 HELCTR|SPEED rows, 74 component diffs). `tests/golden/fictitious.rs::fictitious_helctr_lt_speed` checks the light-time speed against a finite difference of the light-time displacement, independently of C (swisseph-rs/241).
- **Attribution:** UNDOCUMENTED (SE3 bug, fixed upstream without a changelog entry).

### D60 — The SE2 value 4 of `SEFLG_MOSEPH` is dropped from the flags (upstream 8dd922f)
- **Where:** `sweph.c` `SEFLG_MOSEPH_SE2` (4, next to `SEFLG_EPHMASK`); `swe_calc` entry (before `swecalc_1`); `plaus_iflag` (`iflag &= ~SEFLG_MOSEPH_SE2` before the ephemeris choice). Upstream se3work 882be06, 80025ce.
- **Change:** `swe_calc` clears bit 4 and sets `SEFLG_SWIEPH` when neither JPLEPH nor SWIEPH is set. `plaus_iflag` clears bit 4 for every other caller. Before, bit 4 was still computed with the Swiss Ephemeris (`SEFLG_EPHMASK` is JPL|SWIEPH), but it was passed through to the return flag.
- **Effect:** return flags only, positions identical. Mars J2000, before → after: 4 → 2, 4|SPEED 260 → 258, 5 (JPL|4) → 1, 6 → 2 (`swe_calc_ut` with 4 returned 6 before). Upstream `setest/t.exp` changed 146 return flags.
- **API:** `swe_calc[_ut]` and every function whose flags pass through `plaus_iflag`, called with a raw 4 (SE2 programs and language bindings that hard-code the old value). Code that uses the SE3 `SEFLG_MOSEPH` symbol already passes 2.
- **Port:** not adopted, same as D52 (1) (swisseph-rs/239). In the port `CalcFlags::MOSEPH` (4) selects the Moshier backend and `flags_used` reports it. The FFI (`swisseph-ffi`, `CalcFlags::from_bits_retain`) has its own API, not a drop-in for `swe_calc`, so a caller passing 4 asks for Moshier. No golden suite sees the change: the split generators pin `SEFLG_MOSEPH` = 4 (`tests/c-gen/golden_split.h`) and send those cases to the se2 oracle only, and a full regen against b092d62 left every se3 JSON byte-identical (swisseph-rs/251).
- **Attribution:** swephprg3 §2.3 (doc sentence added in the same commit).

### D61 — Built-in Kronos semi-axis 64.81960 → 64.81690 (upstream 7a3526e)
- **Where:** `swemplan.c` `plan_oscu_elem`, the live `SE_NEELY` table (`#define SE_NEELY` at swemplan.c:93), Kronos row (SE_KRONOS = 43, row 3) at swemplan.c:119; 2.10.04 swemplan.c:527. Upstream se3work a3174b6 (2026-11-29). The C comment: "64.81690 as in seorbel.txt and in the older (non-Neely) set of SE2 ... until 27-nov-2026 64.81960".
- **Change:** the semi-major axis of the built-in Kronos row takes the `seorbel.txt` value, so the built-in table and the file now agree. The other 14 rows are unchanged.
- **Effect:** only when no `seorbel.txt` is found (the built-in table is the fallback; this includes `embedded-ephe` with no ephe path). Kronos longitude, from the mean-motion change of ~1.2e-7 °/d: 0.0055° (19.8") at 2026, 0.0129° at 2200, about 0.0043° per century from J1900; distance 0.0027 AU. With `seorbel.txt` (every golden suite before this entry) SE2, SE3 and the port already used 64.81690.
- **API:** `swe_calc[_ut]` SE_KRONOS (and `swe_nod_aps`/`swe_get_orbital_elements` on it) without `seorbel.txt`.
- **Port:** `src/fictitious.rs` `BUILTIN_TABLE` (replaced by the embedded file in D71) follows SE3 unconditionally, with no `Se2Semantics` switch: no se2-pinned suite reaches the built-in table (every se2 generator that computes a fictitious body reads `../../ephe/seorbel.txt`). `tests/golden/fictitious.rs::golden_fictitious_builtin` (`gen_fictitious_builtin.c`: bodies 40..55, 1300–2399, a dir with only `sepl_12/18.se3`) is the first golden comparison of the built-in table. It matches in full, and with the old value it fails on 108 of 112 Kronos rows (swisseph-rs/253).
- **Attribution:** UNDOCUMENTED (found by the pre-0.4.0 source diff, not by the catalogue).

### D62 — `swe_heliacal_ut` returns ERR beyond latitude 90 − obliquity − 0.6° (upstream 186f5fc, 3.00.01)
- **Where:** `swehel.c` `HEL_LAT_REFRACTION 0.6`; `swe_heliacal_ut`, right after the `dgeo[2]` altitude check and before any object handling. Upstream se3work 5bba8d2 (2026-12-09), after a mailing-list report (the VR search ran with `tret = 0` above the polar circles). Decided by Dieter Koch and Victor Reijs.
- **Change:** `latmax = 90 - eps_true - 0.6`, with `eps_true = swe_calc(tjd_ut + swe_deltat_ex(tjd_ut, epheflag), SE_ECL_NUT, epheflag)[0]` and `epheflag = helflag & (SEFLG_JPLEPH|SEFLG_SWIEPH)`. `|geolat| >= latmax` is ERR, with "heliacal events are not computed beyond geographic latitude %.2f N/S ...". This applies to every object, including the Moon, and to both models (the default vis_lim and AVKIND_VR). `swe_heliacal_pheno_ut` and `swe_vis_limit_mag` are unchanged.
- **Effect:** ERR instead of a result for |lat| ≥ ~65.95° (1900) / 65.96° (2026). Before, the default model skipped days without sunrise or sunset ("sun does not rise: try next day"), and VR computed garbage from `tret = 0`. Below the limit the output is bit-identical (upstream setest: only the new 9.3.9–11 cases changed).
- **API:** `swe_heliacal_ut`.
- **Port:** `heliacal.rs` `heliacal_ut` (`HEL_LAT_REFRACTION`), unconditional with no `Se2Semantics` switch: the se2-pinned Moshier half of `gen_heliacal` has no event cases, and every heliacal generator uses latitudes ≤ 47.4°. deltaT comes from `effective_config(epheflag & (JPLEPH|SWIEPH))` and the obliquity from `calc_ecl_nut`, as C does. `gen_heliacal.c` events 12–16 (files half, SE3): Venus morning first at 65.9° N (found, = setest 9.3.9), at 66° N and 66° S (ERR, = 9.3.10–11), the Moon at 66° N, and VR at 66° S (ERR). At jd 2415020.6 the port gives latmax 65.948, and C prints 65.95 (swisseph-rs/254).
- **Attribution:** swephprg3 §29.3 (a), §8.17 (3.00.01).

### D63 — `swe_nod_aps` with SPEED: Earth and Sun restored after the t − dt call (upstream f36abaa, 3.02.00)
- **Where:** `swecl.c` `nod_aps_end` (3.02.00; `swe_ctx_nod_aps` in f36abaa), aberration-speed step of the 4-point loop.
- **Change:** the call that restores the save area after `swe_calc(tjd_et - dt, ipli, ..)` is `swe_calc(tjd_et, ipli, ..)` instead of `swe_calc(tjd_et, SE_SUN, ..)`. The old call did not touch the Earth and Sun for `ipli != SE_MOON`, so each point after the first used those of the previous point's `tjd_et - dt` (`swisseph-c-potential-bugs.md` §12).
- **Effect:** descending node, perihelion and aphelion with SPEED: in our goldens the largest shift is Jupiter's descending node, which lies near the Sun and gets strong deflection: 4.7e-4° geocentric (1950; 1.2e-4° at J2000, the figure upstream quotes) and 7.0e-4° with BARYCTR (J2000). Everything else measured is ≤ 1.5e-5°; Jupiter's descending-node longitude speed up to 0.018 °/d. Positions with SPEED now equal those without. The ascending node and the Moon are unchanged.
- **API:** `swe_nod_aps[_ut]` + SPEED, mean and osculating.
- **Port:** `nodaps::transform_nodaps_output`; the old behaviour stays under `Se2Semantics::nodes_apsides` for the 2.10.04 Moshier goldens. Verified against 2b19744: nodaps files half, `nodes_se3`, `jpl_denum`, `ephemeris_fallback_se3`; `nodes_se3::nod_aps_speed_flag_keeps_positions` checks SPEED against no SPEED on Swiss and JPL, where the positions are bit-identical (swisseph-rs/261).
- **Attribution:** swephprg3 §28.3 (m) (3.02.00).

### D64 — heliacal conjunction search: sign change + bisection instead of Newton (upstream 2e44006, 3.01.01)
- **Where:** `swehel.c` `find_conjunct_sun` and the new `conj_lon_diff`, `conj_is_crossing`, `conj_bisect`.
- **Change:** the old Newton iteration stopped at any negative longitude difference and had no step limit. Now the longitude difference is sampled outwards from the mean date (`tcon[]` + n synodic periods) in steps of 1/20 synodic period, for at most one period each way, until it changes sign in the direction of the wanted conjunction (increasing for the Moon and for Mercury/Venus with event types 3/4, else decreasing); then bisection to 1e-5 day. Bodies without a `tcon[]` row (Pluto, asteroids) start at `tjd_start` and search forward only; before, C read `tcon[]` beyond its end.
- **Effect:** evening lasts of Mercury, up to weeks. Upstream: 894 of 158040 searches change, all of them Mercury evening lasts, the rest agree within 1 s. The seed itself moves by up to 0.16 day in our old Venus/Mars rows, which moves the events by ≤ 7e-8 day.
- **API:** `swe_heliacal_ut`, default (vis_lim) model only; the arcus visionis models do not use the search.
- **Port:** `heliacal.rs` `find_conjunct_sun`, unconditional with no `Se2Semantics` switch: the Moshier half of `gen_heliacal` has no event cases. C returns ERR, not -2, when nothing is found, so the port's message avoids the words that `is_retryable` matches. Goldens: `find_conjunct_sun` for Moon..Pluto × event types 1–4 × 4 dates, and events 17–19 (Mercury at São Paulo 2015 and 1962, Vesta). The dates depend on the atmosphere: with the generator's `datm` the two Mercury events fall on 17 Sep 2015 and 23 Sep 1962 UT; with `datm` all 0, on 19 and 25 Sep (upstream's commit message says 20 and 26 Sep, settings not stated). Rust equals C in both (swisseph-rs/262).
- **Attribution:** swephprg3 §28.4 (a) (3.01.01).

### D65 — heliacal `ObjectLoc` angle 4: temperature and pressure in the right order (upstream c9add29, 3.02.00)
- **Where:** `swehel.c` `ObjectLoc`, `Angle == 4` (apparent altitude).
- **Change:** `AppAltfromTopoAlt(xaz[1], datm[1], datm[0], helflag)`; until 3.01 `datm[0]` (pressure) went into the temperature parameter and `datm[1]` (temperature) into the pressure parameter.
- **Effect:** the refraction of the apparent altitude. Venus in our goldens (1013.25 hPa, 15 °C): 5.594° → 5.741° and 16.385° → 16.440°.
- **API:** none in C: `ObjectLoc` is static and nothing calls it with angle 4. In the port `heliacal::object_loc` is public, so direct callers see it.
- **Port:** `heliacal::object_loc`, unconditional with no `Se2Semantics` switch (no library result depends on it). The `objectloc` section of `heliacal_internals.json` is identical to that of a run against 2b19744 (swisseph-rs/266).
- **Attribution:** UNDOCUMENTED (a comment in `swehel.c` only).

### D66 — heliacal risings and settings always with `swe_rise_trans` (upstream c9add29, 3.02.00)
- **Where:** `swehel.c` `my_rise_trans`; `calc_rise_and_set` removed.
- **Change:** until 3.01, planets below 63° latitude used `calc_rise_and_set`: fixed 34.5' refraction, two secant steps, and without `SE_HELFLAG_HIGH_PRECISION` no nutation and true positions. Now every body goes to `swe_rise_trans` with `datm[0]`, `datm[1]` and apparent positions. A planet given by name is passed as a body, with an empty star name.
- **Effect:** upstream (6496 events): start and end of visibility move by a median of 0.3 s, optimum time by 5–16 s (at most 98 s), 20 events change by one day, and the search is 2–12 % slower. Our goldens: `heliacal_ut` start/end < 1 s except one Moon start (6.6 s), optimum 2–8 s, but 52 s (Sirius, Athens) and 93 s (Moon, Mecca); the arcus visionis events ≤ 0.003 s. `heliacal_pheno_ut`: 97 values, `RiseO`/`RiseS` ≤ 9 s, `Lag` ≤ 5.2 s, `TfirstVR`/`TlastVR` ≤ 8.2 s. A planet or Moon that does not rise or set now gives -2 at every latitude; the fast path had no check and gave NaN.
- **API:** `swe_heliacal_ut`, `swe_heliacal_pheno_ut`. `swe_vis_limit_mag` does not use risings.
- **Port:** `heliacal::my_rise_trans`. The old path stays under `Se2Semantics::heliacal_fast_rise_set`: the 2.10.04 Moshier pheno goldens need it (`TfirstVR` of Venus is 6.6 s off without it). `calc_rise_and_set` is no longer public. Verified against 2b19744: the heliacal files half and `heliacal_internals` (swisseph-rs/267).
- **Attribution:** swephprg3 §28.3 (b) (3.02.00).

### D67 — sidereal ECL_T0 / SSY_PLANE houses: whole-sign cusps on sidereal sign boundaries (upstream c9add29, 3.02.00)
- **Where:** `swehouse.c` `sidereal_houses_frame` (replaces `sidereal_houses_ecl_t0` and `sidereal_houses_ssypl`).
- **Change:** 'W' is computed as 'E' and each shifted cusp is cut with `cusp -= fmod(cusp, 30)`, as `sidereal_houses_trad` already did. Until 3.01 the whole signs of the auxiliary frame were shifted by the ayanamsa, so the cusps lay inside the sidereal signs. Cusp speeds of 'W' are 0 (until 3.01: the frame motion, about 7e-5 °/d). Also: 'n' behaves as 'N', and `ascmc[8]` stays 0 instead of being shifted.
- **Effect:** 'W' cusps only. Lahiri at J2000, 51.5° N: cusp 1 is 0° instead of 336.15°. No other system moves in our goldens.
- **API:** `swe_houses_ex[2]` with SE_SIDBIT_ECL_T0 / SE_SIDBIT_SSY_PLANE, and the modes that imply ECL_T0 (J2000, J1900, B1950, GALALIGN_MARDYKS).
- **Port:** `houses::sidereal_base_houses`, `apply_sidereal_shift` and `pin_sign_cusp_speeds`, shared with the traditional mode. Unconditional with no `Se2Semantics` switch: no 2.10.04 golden has 'W' in these modes. 'n' already parsed as `EqualAries`, and `AscMc` has no element 8. Verified against 2b19744: `houses::sidereal_geom` (now also 'N') and `vec_angle::houses_ecl_t0_ssy_plane`, the latter bit-for-bit (swisseph-rs/263).
- **Attribution:** swephprg3 §28.3 (d) (3.02.00).

### D68 — apparent Moon: no step at the Earth's (EMB) segment boundaries (upstream 7922b61, 3.01.01)
- **Where:** `sweapp.c` `app_pos_etc_moon` 1349–1359 (3.02.00; `sweph.c` in 7922b61), Swiss branch of both light-time passes.
- **Change:** if the EMB segment that serves `t = teval - dt` ends before `teval` (`pldat[SEI_EMB].tseg1 < pdp->teval`), the Earth at `t` is `xe = earth(teval) - (teval - t) * earth_speed(teval)`, with the speed of `teval`. Adjacent segments differ by some 10 m, so until 3.01.00 the Earth at `t` and at `teval` did not fit together during the light-time (~1.3 s) after a boundary.
- **Effect:** in those windows only: a step of up to 47 mas (upstream; mostly 5–20 mas, at all 30033 boundaries) becomes < 0.005 mas. Everything else is bit-identical. `swe_mooncross_ut` no longer hangs for a longitude inside a step.
- **API:** `swe_calc[_ut]` SE_MOON apparent on Swiss files, all centres. JPL is not affected, and C did not change `swe_calc_pctr`.
- **Port:** `calc.rs` `retarded_moon_earth`, with `PositionProvider::emb_segment_end` (`None` except on Swiss files). Under `Se2Semantics::moon_light_time` the old step stays. Verified against 2b19744: new suite `moon_segment_boundary` (9 EMB boundaries and 2 file-change dates, 7 flag sets, and the `mooncross_ut` case), positions at 1e-10, speeds at 1e-7 (swisseph-rs/264).
- **Attribution:** swephprg3 §28.4 (b) (3.01.01).

### D69 — heliacal arcus visionis walks limited to one day, new moon search to 60 days (upstream c9add29, 3.02.00)
- **Where:** `swehel.c` `heliacal_ut_arc_vis` (`SE_HELFLAG_AVKIND_VR` and `SE_HELFLAG_AVKIND_PTO` loops), `moon_event_arc_vis`.
- **Change:** the two one-minute walks stop after one day and return -2, which `swe_heliacal_ut` retries in the next period: "no minimum of the arcus visionis within one day" (VR), "the object does not rise or set (circumpolar)" (PTO). Until 3.01 they had no end. The new moon search stops after 60 days with ERR and checks the return value of `swe_pheno_ut`. PTO also returns OK instead of the flags of its last position call.
- **Effect:** PTO with a circumpolar star is an error: Capella at 47° N, "no heliacal date found within 5 synodic periods". Other events do not move.
- **API:** `swe_heliacal_ut` with an `SE_HELFLAG_AVKIND_*` flag.
- **Port:** `heliacal::heliacal_ut_arc_vis`, `moon_event_arc_vis`, with no `Se2Semantics` switch. The port had caps of 10000 steps: PTO then used the time it had reached (a made-up date), VR gave an error that was not retried. Also fixed: with VR and PTO both set, a reversed VR walk reversed the PTO walk too, which C never did. Verified against 2b19744: the `*_pto`, `*_vr` and `*_vr_pto` cases of `heliacal_files.json`. The VR and new moon limits have no golden, since no input that reaches them is known; a unit test checks which limits are retried (swisseph-rs/265).
- **Attribution:** swephprg3 §28.3 (j) (3.02.00).

### D70 — global eclipse and occultation searches reject impossible types (upstream c9add29, 3.02.00)
- **Where:** `swecl.c` `sol_eclipse_when_glob_body` ~1459, `swe_ctx_lun_occult_when_glob` ~1749–1795, before the normalisation of D37.
- **Change:** `SE_ECL_PENUMBRAL` is removed first; alone it is ERR. The PARTIAL|CENTRAL check runs after that, and for occultations again after the annular types are removed. For a star given by name, PARTIAL without another type is ERR, and with other types it is dropped.
- **Effect:** these masks were searched to the end of the ephemeris. For Regulus, PARTIAL returned an event thousands of years later. Masks with a possible type find the same events, except that a star never gives a partial occultation.
- **API:** `swe_sol_eclipse_when_glob`, `swe_lun_occult_when_glob`.
- **Port:** `eclipse::strip_penumbral`, `reject_central_partial` and the star block in `lun_occult_when_glob`, with no `Se2Semantics` switch (no Moshier golden needs the old behaviour). The errors are `Error::CError`. Verified against 2b19744: `sol_glob_ifltype` and `occ_when_glob_ifltype` in `eclipse_files.json`; the tests require `CError`, since a search to the end gives `BeyondEphemerisLimits` (swisseph-rs/268). The port also rejects ANNULAR_TOTAL|NONCENTRAL for an occultation of the Sun, which C does not (swisseph-rs/276, `swisseph-c-potential-bugs.md` §15).
- **Attribution:** swephprg3 §28.3 (f) (3.02.00).

---

### D71 — All `seorbel.txt` bodies are built in (SE3 3.02.00, §28.3 a)
- **Where:** `seorbel_dat.c` `swi_builtin_fict[]` (30 records, generated by `mkbuiltin.c` from `ephe/optional/seorbel.txt` with the file parser); `swemplan.c` `fict_load`, `read_elements_file`.
- **Change:** without a `seorbel.txt` C uses these records through the same code as the file. `plan_oscu_elem` (15 bodies) remains only for `SE3_NOBUILTIN` builds.
- **Effect:** only without `seorbel.txt`. Bodies 55–69 (Vulcan to the two Mercury test records) are computed instead of returning ERR. The elements of 40–54 are the same bit for bit, but their angles now go through `swe_degnorm` (Nibiru's node −44.567° → 315.433°), which can change the last digits. Five names are now those of the file: Vulcanus (was Vulkanus), Leverrier (Neptune), Adams (Neptune), Lowell (Pluto), Pickering (Pluto). A number past the last record gives "elements for planet N not found".
- **API:** `swe_calc[_ut]`, `swe_get_planet_name` and the functions built on them, fictitious bodies without `seorbel.txt`.
- **Port:** `FictitiousCatalog::builtin()` parses `src/seorbel.txt`, an unmodified copy of the upstream file, with the file parser. To update: copy the upstream file and regenerate `fictitious_builtin`. No `Se2Semantics` switch, as for D61. `tests/golden/fictitious.rs::golden_fictitious_builtin` covers bodies 40..70. VEA (65, 80000 AU) has a speed tolerance of 6e-5 AU/day: one ulp of a coordinate over `DEFL_SPEED_INTV`; with NOGDEFL it equals C bit for bit (swisseph-rs/270).
- **Attribution:** §28.3 a (names and `swe_degnorm` UNDOCUMENTED).

### D72 — The stars of `sefstars.txt` are built in (SE3 3.02.00, §28.3 a, g)
- **Where:** `sefstars_dat.c` `swi_builtin_stars[]` (1351 records, generated by `mkbuiltin.c` from `ephe/optional/sefstars.txt` with the file parser); `swefixstar.c` `open_star_file`, `load_all_fixed_stars`, `swe_ctx_fixstar2`, `swe_ctx_fixstar2_mag`.
- **Change:** without a star file C searches these records as it does those of the file (1134 sequential numbers, 761 names). When the file is there but has a bad record, the error for a star not found gives that reason (g). The 8 ayanamsa stars of `get_builtin_star` still come first in `swe_fixstar2`.
- **Effect:** only without `sefstars.txt`: stars are computed instead of returning ERR.
- **API:** `swe_fixstar2[_ut|_mag]` and every function that takes a star name.
- **Port:** opt-in, cargo feature `embedded-stars` (off by default, like `embedded-ephe`). `stars::load_catalog` parses `src/sefstars.txt`, an unmodified copy of the upstream file, with the file parser. To update: copy the upstream file, regenerate `fixstar_builtin` and adjust the counts in `test_embedded_catalog`. It is not `ephe/sefstars.txt`, which is a larger catalogue. Reason (g) is ported without the feature too (`StarCatalog::search`). The port also reports a file that exists but cannot be read; C takes any failed `fopen` as "no file" and uses the built-in stars. The port never read `fixstars.cat`, which C still prefers to the built-in stars. `tests/golden/fixstar_builtin.rs` compares every number, name and designation with C (swisseph-rs/271).
- **Attribution:** §28.3 a, g.

## 11. JPL (swejpl.c)

No semantic change. JPL-related deltas live in sweph.c/swephlib.c: D14 (JPLHOR_APPROX RA table bug), D15 (JPLHOR cache reset), D53 (no fallback).
3.02.00 checks the header for damage; ported, see §12 (swisseph-rs/272).

---

## 12. Upstream updates after the catalogue

How to do one: read each commit's C diff (`git -C ../swisseph3 show <sha> -- '*.c' '*.h'`), then
run `tools/regen-golden.sh` with no arguments and the golden suite, and trace every JSON diff to
a commit. A commit that changes library output gets a D-entry above; the rest get one line here.
`tests/golden-data/oracle-commits.tsv` shows which commit each JSON came from.

### 9dfb029 → b092d62 (pulled 2026-12-08, swisseph-rs/251)
A full regen against b092d62 left every se3 JSON byte-identical to the committed one, including
the 35 suites whose JSON was last committed before the pull (and eclipse/pheno, committed
around the oracle rebuild). The golden suite passes.

| commit | C change | library effect |
|---|---|---|
| 8dd922f | `swe_calc`/`plaus_iflag` drop a raw `SEFLG_MOSEPH` 4 | return flags only → **D60**, not adopted |
| 8ba9664 | swecl.c greatest-eclipse comments | none (comments only) |
| 62c91c7 | fictitious HELCTR light-time speed | **D59**, ported in 246cf93 (swisseph-rs/241) |
| d6c2341 | swehouse.c `saved_sundec` (Sunshine 'I', `swe_house_pos` with `ascmc[9] == 99`) made TLS | none: a C thread-sharing fix; the stateless port passes the declination explicitly |
| 1100d0d | `swe_set_ephe_path` keeps the DE number in an `int32` (was a `double`) | none: compiler warning only; DE numbers are integers, so the value is the same |
| cf5b72b | `precess_3` caches the last 8 precession matrices (keyed by date, method, Owen JPLHOR bits) | none: the cache returns the same matrix; regen and setest unchanged. Performance only, the port has no cache to mirror |
| 7d153df | `swi_fopen`: a file in the current directory gets the path `./name`, so a bare name means a built-in file (`swe_get_current_file_data`) | none for the port: `read_dir(".")` already yields `./name`, an empty `ephe_path` errors (`read_dir("")` fails), so only embedded files have bare names (`SwissEphFile::path`, `is_embedded`) |
| 3100867 | `fmemopen` for the built-ins on macOS ≥ 10.13 / iOS ≥ 11; without `fmemopen`, the tmpfile copy is made once | none: file I/O on non-glibc platforms only; the port reads the built-ins from `&'static [u8]` |
| 351fc75, b092d62 | `windows/` DLLs and readme | none |

### b092d62 → 25510ef (pulled 2026-12-09, swisseph-rs/254; SE 3.00.01)
A full regen against 25510ef changed only `heliacal_files.json`, through the five new D62 cases
in `gen_heliacal.c`. Every other se3 JSON is byte-identical, and the golden suite passes.

| commit | C change | library effect |
|---|---|---|
| 186f5fc | `swe_heliacal_ut` latitude limit 90 − obliquity − 0.6° | **D62**, ported (swisseph-rs/254) |
| dcad0c3 | `SE_VERSION` 3.00.01, `bin/swetest`, Windows DLLs | none: version string only; the port does not mirror `swe_version` |
| 25510ef | swephprg3 for 3.00.01: §29.3 release notes, §29.4 (j), (o), (p) | none: docs. §29.4 (o) is D22/D23, and (p) lists D1–D6, D9–D11, D13, D41, D61 and the eclipse entries |

### 62dd0c9 → 2b19744 (pulled 2026-12-17; SE 3.01.01 and 3.02.00, swisseph-rs/272)
The oracle is upstream `main` at 2b19744, not the tag `v3.02.00`. After the tag the library code
changed only in the star data and in `SE3_NOBUILTIN` guards, but c9a4dbe replaced
`seplm42.se3` and `seplm132.se3`. `ephe/se3/` must hold the new files: with the old `seplm42.se3`,
`calc_ut(406157.4177662037, Sun)` is out of range.

Full regen, after the D63–D69 suites had been regenerated with their ports. Three JSONs changed:
- `file_boundary`, `fixstar_aya_boundary`: the rebuilt `seplm42.se3`. Only dates at -4200 and -3600
  change, by at most 4.9e-7, and the 32 cases at -3600 that were out of range now have values
  (17 and 15 rows). The port matches all of it.
- `fictitious_builtin`: all `seorbel.txt` bodies are now built in (§28.3 a, D71). Regenerated with
  swisseph-rs/270.

Release notes, swephprg3 §28.3 (3.02.00) and §28.4 (3.01.01):

| note | subject | disposition |
|---|---|---|
| 28.3 a | source files split | none: no result change |
| 28.3 a | all `seorbel.txt` bodies built in | **D71**, ported (270) |
| 28.3 a | fixed stars built in | **D72**, ported (271) as the opt-in feature `embedded-stars` |
| 28.3 b | heliacal risings and settings with `swe_rise_trans` | **D66**, ported (267) |
| 28.3 c, 28.4 a | heliacal conjunction search | **D64**, ported (262) |
| 28.3 d | sidereal whole-sign houses | **D67**, ported (263) |
| 28.3 e | `swe_house_pos` A, E, O: last digit (≤ 4.4e-15 houses) | ported (279): `houses::house_pos_mc` is `swe_degnorm(swi_armc_to_mc())` as in C 3.02 `hpos_A`/`hpos_O`; the 3.01 copy normalized before the `+180` too, one ULP off for ARMC in (90, 180) in D, O, S. No `Se2Semantics` switch (no 2.10.04 golden has `house_pos`). Bit for bit: `houses::house_pos_mc` |
| 28.3 f | impossible eclipse and occultation types | **D70**, ported (268) |
| 28.3 g | star file: memory leak, error text | leak not applicable; a damaged file is named as the reason: **D72**, ported (271) |
| 28.3 h | undefined reads, `swe_lun_eclipse_how` writing to `geopos` | not applicable: C memory safety; the port takes `geopos` by value |
| 28.3 i | swetest eclipse lists | not applicable: CLI only |
| 28.3 j | `AVKIND_PTO`, new moon search limit | **D69**, ported (265) |
| 28.3 j | pass limits: crossings, orbit distances, Kepler equation | ported (272): `MAX_NODE_SCAN_DAYS`, `MAX_DIST_STEPS`, `KEPLER_MAX_ITER`. The longitude crossings already had limits. No result changes for valid input |
| 28.3 j | unknown nutation model number, empty star file | not applicable: models are enums; no `qsort` on a null pointer |
| 28.3 j | `datm`/`dobs` of the caller left unchanged | ported (269): the heliacal functions take `&[f64; 4]`/`&[f64; 6]`; `heliacal::default_heliacal_parameters` returns the completed copies. The C ABI is unchanged |
| 28.3 k, 28.4 c, d | star and magnitude caches after `swe_close` | not applicable: no caches |
| 28.3 k, 28.4 e | stale `serr` after a built-in file | not applicable: no `serr` |
| 28.3 k | `swe_solcross` with `SEFLG_HELCTR` does not return | the port returned `NoConvergence`, except `Ok(NaN)` for longitude 0 (C 3.02.00 also returns NaN there); now always `NoConvergence` (272) |
| 28.3 k, 28.4 b | apparent Moon at EMB segment boundaries | **D68**, ported (264) |
| 28.3 l | `SEFLG_JPLHOR` without EOP files | fixed (277). `swe_get_ayanamsa_ex` and `swe_gauquelin_sector` pass raw flags to `calc_nutation`, which in 3.02 (swephlib.c:2150) drops JPLHOR and adds JPLHOR_APPROX on JPLEPH; the port's `nutation()` now does the same (it treated JPLHOR as IAU1980 with no offset, up to 64 mas on JPL before 1962, ~7 mas on Swiss). Separately, older than 3.02: `swi_get_ayanamsa_ex` masks iflag to EPHMASK \| NONUT (swesid.c:295), but the port passed the Horizons bits to precession and the model correction, ±0.3" at 1900/2100 with JPLHOR. Golden `ayanamsa_horizons_se3` |
| 28.3 l | `SEFLG_JPLHOR` | not applicable: C crashes; checked, the port returns results and errors normally |
| 28.3 l | star near a pole in `swe_rise_trans_true_hor` | fixed (281). C no longer crashes: it keeps at most 4 culminations (`if (nculm < 3)`, swecl.c:4725), where 3.01 wrote past `tculm[4]`. The port kept every extremum and now keeps 4. The difference that showed in results was elsewhere. At lat ±90 the altitude is flat, `find_maximum` divides by zero and the culminations are NaN or inf. C's insertion test `tculm[i] < tc[j]` is false for those, so C never inserts them. The port inserted them (`partition_point`), and a NaN height passed the sign test as a crossing, so it returned `Ok(inf)` where C returns -2 (55 of 122880 probe calls). Golden `riseset::pole`. At lat 89.9999 star rises also differed, by up to 1e-4 day with 3 or fewer culminations (283): not the culmination logic, but a topocentric star 3e-10 deg off, amplified by the flat altitude curve. C's `fixstar_calc_from_struct` passes only `SEFLG_SPEED` to `swi_deflect_light`, so light deflection uses the geocentric Earth even under TOPOCTR; the port used the observer. Fixed, and rise/set for stars now also does C's `xc` `azalt_rev` round trip (not under GEOCTR_NO_ECL_LAT, 286). Not a 3.02 change: 3.01 behaves the same. Goldens `riseset::pole` (bit-exact) and `fixstar::golden_fixstar_topo` (bit-exact) |
| 28.3 l | NaN and huge dates | fixed (272): on the JPL backend a NaN date gave `Ok(NaN)` for Sun to Pluto, true node and osculating apogee; now `BeyondEphemerisLimits`. Other backends and bodies already returned errors |
| 28.3 l | damaged data files | JPL header checks ported (272), see below. Text files read safely. `.se1`/`.se3` planet records: checks o, p, q ported (278), header CRC l/n ported (282), see below. Known differences that stay: a `seorbel.txt` field with more than 15 tokens, or a number with an exponent (`1e5`), is accepted by the port and is invalid in C 3.02 (`fict_parse_expr`, swemplan.c:284: `SWI_FICT_NTOK` 16 tokens including the end token, numbers scanned over `0123456789.` only); the old `fixstars.cat` format is not read |
| 28.3 l | object names, negative ayanamsa mode, planet -1 | not applicable: string slices and enums |
| 28.3 m | `swe_nod_aps` with `SEFLG_SPEED` | **D63**, ported (261) |
| 28.3 n | documentation | none |
| not in the notes | heliacal `ObjectLoc` angle 4 | **D65**, ported (266) |
| not in the notes | heliacal `TopoAltfromAppAlt` (swehel.c:456) calls `swi_calc_astronomical_refr`, ending in `/ 60.0`; the old inline copy ended in `* Min2Deg` | ported (280): `heliacal::topo_alt_from_app_alt` uses `azalt::calc_astronomical_refr`, removing the duplicated Sinclair formula. 1 ulp on ~6% of inputs, reaching `AppAltfromTopoAlt`, `vis_limit_mag`, `heliacal_pheno_ut` and the searches. No `Se2Semantics` switch: the 2.10.04 heliacal goldens pass unchanged. Bit for bit: `heliacal_internals::golden_topo_alt_sweep` (5646 cases) |

Commits with C changes outside c9add29 (3.02.00): 2e44006 (D64), 7922b61 (D68), f36abaa (D63), 5a49a57
(caches and `serr`, 28.4 c–e), 816e133 (swetest), 00ba789 (`SE3_NOBUILTIN`), 2b19744 (star data:
`sefstars_dat.c`, 1351 stars; for swisseph-rs/271). The rest are documentation, data files and binaries.

Damaged files (swisseph-rs/272): random mutations, looking for panics and calls that take over 5 s.
`sefstars.txt`, `seorbel.txt`, `swe_deltat.txt`, 4000 each: none. JPL (first 60 records of
de200.eph), 4000: 15 panics from the coefficient pointers (`ipt`) in the header. `parse_header` now has the
checks C has since 3.02.00 (pointers inside the record, ncf ≤ 18, na ≤ 1000, start before end,
record size ≤ 3000), and also rejects a missing planet, Moon or Sun. Same mutations after that:
none. A flipped bit in a coefficient is not detected, here or in C.

The 272 mutations of `sepl_18.se3` missed the per-planet records, which `parse_file` read
unchecked (swisseph-rs/278). A zero or tiny `dseg`, or `tfstart = -1e300`, made the segment index
saturate and `iseg * 3` overflow (a panic in debug, "coord header out of bounds" in release); a
negative `dseg` gave a wrong `Ok` (Jupiter at 87.82° instead of 25.25°); `ncoe` 60 and body
number 25 were accepted. `parse_file` now has the checks of C 3.02 `read_const_planet`
(swefile.c:1189, 1219, 1242), for every file type, with C's letter in the message: o, a body
number below 0 or in 18..9000 (rejects the whole file, as C does); p, `ncoe` outside 1..41; q,
`tfstart > -1e9`, `tfend < 1e9`, `tfstart < tfend`, `dseg > 0`, `(tfend - tfstart) / dseg < 1e8`,
written so that NaN fails. A negative `lndx0` is not checked at load, in C either (its `fseek`
fails at calc time); `unpack_segment` now returns `FileFormat` for it instead of overflowing.
The header CRC is checked too (swisseph-rs/282), as C `read_const` does (swefile.c ~1377-1400):
`swi_crc32` (swephlib.c:4083; MSB-first, polynomial 0x04c11db7, preload 0xffffffff, complemented
result, i.e. CRC-32/BZIP2) over every byte before the CRC field, compared with the stored value
in the file's byte order. Order as in C: the stored value is read first, then l (more than
512 = `2 * AS_MAXCH` bytes before the CRC; until 3.01.01 C allowed one more, sec-11), then n
(mismatch). m (short read) cannot occur on an in-memory buffer. The CRC covers the text lines,
the file dates, nplan, the body numbers and the asteroid name field, so a body number changed
to another valid one (which passes o and was served under the wrong body) is now rejected. It
does not cover the planet records or coefficients. All 241 files in `ephe/` and the
`embedded-ephe` data pass. A hand-edited header is refused, as in C.

---

## Summary

| id | subsystem | §29.3 | affected API | magnitude |
|---|---|---|---|---|
| D1 | pipeline speed | UNDOCUMENTED | `swe_calc` SPEED apparent, `swe_calc_pctr` | 1e-7–1e-6 °/d |
| D2 | pipeline speed | UNDOCUMENTED | `swe_calc` SPEED apparent | dist speed ≤ 1.8e-6·r/d |
| D3 | pipeline speed | UNDOCUMENTED | `swe_calc`/`fixstar`/`pctr` SPEED, ecliptic of date | ≤ 1.1e-5 °/d |
| D4 | Moon light-time | UNDOCUMENTED | Moon apparent (+ eclipses etc.) | ≤ ~2 mas |
| D5 | Moon light-time | UNDOCUMENTED | Moon apparent, `swe_calc_pctr` Moon | ≤ 0.3 mas |
| D6 | Moon speed | UNDOCUMENTED | Moon SPEED apparent | ≤ 4e-5 °/d |
| D7 | heliocentric aberr. | (f) | `swe_calc` HELCTR + return flags | ≤ 0.01" |
| D8 | SPEED3 | UNDOCUMENTED | `swe_calc` SPEED3 | ≤ 1.3e-3 °/d |
| D9 | topocentric | UNDOCUMENTED | all TOPOCTR | Moon ≤ 0.16" |
| D10 | topocentric | UNDOCUMENTED | all TOPOCTR | Moon ≤ 0.4 mas |
| D11 | topocentric (WGS84) | UNDOCUMENTED | all TOPOCTR | Moon ~0.2 mas |
| D12 | precession | (b) | all date-frame positions, houses, sidtime, ayanamsa | 0 in 0–4000 CE; ≤ 237" |
| D13 | precession speed | UNDOCUMENTED | all SPEED in date frames | ≤ 4e-7 °/d |
| D14 | JPLHOR_APPROX | UNDOCUMENTED (SE3 bug) | `swe_calc` JPLHOR_APPROX 2012–13 | UB — do not port |
| D15 | cache (stateful) | UNDOCUMENTED | `swe_nod_aps` after JPLHOR calc | retire tolerance #4 |
| D16 | astro models (stateful) | UNDOCUMENTED | `swe_set_astro_models` | config |
| D17 | sid mode (stateful) | UNDOCUMENTED | `swe_set_sid_mode` PREC_ORIG | config |
| D18 | Delta T table | (j) | `swe_deltat*`, all `_ut` | ≤ 0.28 s |
| D19 | Delta T file | (k) | `swe_deltat*` with user file | file only |
| D20 | Delta T tid acc | UNDOCUMENTED | `swe_deltat_ex` 0/MOSEPH | s at −3000 |
| D21 | `swe_calc_ut` flags | UNDOCUMENTED | `swe_calc_ut` | none (edge) |
| D22 | leap-second file | (e) | UTC functions | file only |
| D23 | UTC after table | UNDOCUMENTED | `swe_utc_to_jd`, `swe_jdet_to_utc`, `swe_jdut1_to_utc` | ΔT−69.184 s (future) |
| D24 | mean node/apogee | (a) | MEAN_NODE/MEAN_APOG, `swe_nod_aps` Moon mean | 0 in 1000–3000; ~1° remote |
| D25 | `swe_nod_aps` mean | UNDOCUMENTED | nod_aps mean perihelion lat speed | ° scale |
| D26 | `swe_nod_aps` J2000 | UNDOCUMENTED | nod_aps + J2000 | 0.47"/yr from 2000 |
| D27 | `swe_nod_aps` osc | UNDOCUMENTED | nod_aps osculating | 0.01–0.02" |
| D28 | `swe_nod_aps` flags | UNDOCUMENTED | nod_aps + J2000/SIDEREAL | ≤ 17" |
| D29 | true node speed | UNDOCUMENTED | TRUE_NODE/OSCU_APOG EQUATORIAL SPEED | ≤ 1.1e-5 °/d |
| D30 | intp apsides | UNDOCUMENTED | INTP_APOG/PERG apparent | ≲ mas |
| D31 | eclipses/pheno | (h) | eclipse/occult how/when_loc, `swe_pheno` | attr ≤ 3e-7, t ≤ 4.7e-10 d |
| D32 | solar eclipse umbra | UNDOCUMENTED | sol eclipse / occult where, how, when_* | type, attr[1], totality |
| D33 | solar eclipse attr[8] | UNDOCUMENTED | sol eclipse where/how/when_loc attr[8] | ≤ 5e-4 |
| D34 | eclipse_where | UNDOCUMENTED | `swe_sol_eclipse_where`, `swe_lun_occult_where`, glob | ≤ 45 km, ≤ 16 s |
| D35 | Earth radius (eclipses) | UNDOCUMENTED | lunar/solar eclipse, occult | ~5e-7 rel |
| D36 | glob maximum | UNDOCUMENTED | `swe_sol_eclipse_when_glob`, `swe_lun_occult_when_glob` | ≤ 6 s |
| D37 | glob ifltype | UNDOCUMENTED | same | which event found |
| D38 | occult local max | UNDOCUMENTED | `swe_lun_occult_when_loc` | ≤ 1.1 s |
| D39 | eclipse local tret | UNDOCUMENTED | `swe_sol_eclipse_when_loc` tret[5,6] | 0 vs stale |
| D40 | lunar eclipse max | UNDOCUMENTED | `swe_lun_eclipse_when[_loc]` | ≤ 6 s |
| D41 | pheno Saturn | UNDOCUMENTED | `swe_pheno` Saturn attr[4] | ≤ 0.034 mag |
| D42 | rise/set | UNDOCUMENTED | `swe_rise_trans` 56–65° lat | ≤ 13 s |
| D43 | transit | UNDOCUMENTED | `swe_rise_trans` MTRANS/ITRANSIT | ≤ 1.8 s |
| D44 | houses 'H' | UNDOCUMENTED | `swe_houses*` 'H' | 180° flips |
| D45 | sidereal houses | (m) | houses ECL_T0/SSY_PLANE | ≤ 0.0004" |
| D46 | heliacal | UNDOCUMENTED | `swe_heliacal*`, `swe_vis_limit_mag` | ~6e-8 rel |
| D47 | fixed star dist speed | (g) | `swe_fixstar*` xx[5] | ≤ 100 % of value |
| D48 | fixed star sidereal | (c) | `swe_fixstar[_ut]` SIDEREAL SPEED | ~1.4e-4 °/d |
| D49 | fixed star SgrA* | UNDOCUMENTED | built-in Gal. Center | 34 mas |
| D50 | `swe_cs2degstr` | UNDOCUMENTED | `swe_cs2degstr` | rounding ±1" |
| D51 | `swe_cs2timestr` | UNDOCUMENTED | `swe_cs2timestr` t<0 | format |
| D52 | Moshier removal | (a) | SEFLG_MOSEPH, all fallbacks | behaviour |
| D53 | JPL fallback | UNDOCUMENTED | SEFLG_JPLEPH w/o file | ERR vs SWIEPH |
| D54 | built-in ephemeris | (a) | no-file calcs 1200–2400 | behaviour |
| D55 | file layout | (a) | ephemeris file I/O | data source |
| D56 | main asteroid range | (a) / UNDOCUMENTED | SE_CERES..SE_VESTA, asteroids | ERR outside |
| D57 | read error (stateful) | UNDOCUMENTED | file errors | none |
| D58 | default path | UNDOCUMENTED | path search | config |
| D59 | fictitious HELCTR speed | UNDOCUMENTED (SE3 bug, fixed upstream 62c91c7) | `swe_calc` fictitious HELCTR SPEED | ≤ 0.74 °/d; ported as fixed (241) |
| D60 | raw `SEFLG_MOSEPH` 4 | §2.3 (upstream 8dd922f) | `swe_calc*` / `plaus_iflag` callers passing 4 | return flags only; not adopted (251) |
| D61 | built-in Kronos semi-axis | UNDOCUMENTED (upstream 7a3526e) | `swe_calc` SE_KRONOS without `seorbel.txt` | ≤ 0.026° in 1300–2400; ported (253) |
| D62 | heliacal latitude limit | §29.3 a, §8.17 (upstream 186f5fc) | `swe_heliacal_ut` | ERR for \|lat\| ≥ 90 − ε − 0.6 (~65.95°); ported (254) |
| D63 | `swe_nod_aps` + SPEED | §28.3 m (upstream f36abaa) | `swe_nod_aps` descending node, perihelion, aphelion | ≤ 7e-4° (Jupiter's node), else ≤ 1.5e-5°; ported (261) |
| D64 | heliacal conjunction search | §28.4 a (upstream 2e44006) | `swe_heliacal_ut`, default model | Mercury evening lasts, up to weeks; ported (262) |
| D65 | heliacal `ObjectLoc` angle 4 | UNDOCUMENTED (upstream c9add29) | none in C; `heliacal::object_loc` in the port | 0.15° at 5.7° altitude; ported (266) |
| D66 | heliacal risings and settings | §28.3 b (upstream c9add29) | `swe_heliacal_ut`, `swe_heliacal_pheno_ut` | median 0.3 s (start/end), 5–16 s (optimum, ≤ 98 s); ported (267) |
| D67 | sidereal ECL_T0 / SSY_PLANE 'W' houses | §28.3 d (upstream c9add29) | `swe_houses_ex[2]` | cusps up to 30°; ported (263) |
| D68 | Moon light-time at EMB segment boundaries | §28.4 b (upstream 7922b61) | `swe_calc` Moon apparent, Swiss files; `swe_mooncross` | up to 47 mas for 1.3 s after a boundary; ported (264) |
| D69 | heliacal arcus visionis walk limits | §28.3 j (upstream c9add29) | `swe_heliacal_ut` with AVKIND flags | ERR for circumpolar stars with PTO; ported (265) |
| D70 | impossible types in global searches | §28.3 f (upstream c9add29) | `swe_sol_eclipse_when_glob`, `swe_lun_occult_when_glob` | ERR at once instead of a search to the end; ported (268) |
| D71 | built-in fictitious bodies | §28.3 a (upstream c9add29) | `swe_calc*`, `swe_get_planet_name` without `seorbel.txt` | bodies 55–69 instead of ERR, five names; ported (270) |
| D72 | built-in fixed stars | §28.3 a, g (upstream c9add29, 2b19744) | `swe_fixstar2*` and star names without `sefstars.txt` | stars instead of ERR; ported (271), feature `embedded-stars` |
