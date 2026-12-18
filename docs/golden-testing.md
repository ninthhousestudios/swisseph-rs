# Golden Data Testing Harness

Differential tests that assert our Rust output matches the C Swiss Ephemeris library bitwise-exactly (or within epsilon for iterative functions).

## How it works

1. C generators (`tests/c-gen/gen_*.c`, `tools/golden_gen.c`) link against a C oracle's `libswe.a` (SE3 or 2.10.04, see "C oracles") and call C functions with curated edge-case inputs
2. It outputs JSON golden data files to `tests/golden-data/`
3. Rust integration tests (`tests/golden/`) deserialize the JSON and compare against our implementations

## Structure

```
tools/
  golden_gen.c      # C generator — one gen_<module>() function per module
  Makefile           # builds golden_gen, runs it to produce JSON

tests/
  golden/
    main.rs          # test crate root — shared assertion helpers
    date.rs          # date module golden tests
  golden-data/
    date.json        # generated fixture data (checked into git)
```

## Adding a new module

1. **C side**: add a `gen_<module>()` function in `golden_gen.c` and a new `argv[1]` case in `main()`. Add a Makefile target for the new JSON file.
2. **Generate**: `cd tools && make generate`
   **Star names**: C functions that take a star name (`swe_rise_trans*`, `swe_lun_occult_*`,
   `swe_heliacal_*`, `swe_vis_limit_mag`, `swe_gauquelin_sector`) use the legacy *prefix*
   lookup, so an inexact name makes C silently compute a different star ("Polaris" → Polaris
   Australis, swisseph-rs/235). Pass every star name through `gen_require_star` /
   `gen_star_buf` / `gen_require_heliacal_object` (`tests/c-gen/golden_star.h`), which abort
   the generator unless the exact (fixstar2) and legacy lookups resolve to the same record.
3. **Rust side**: add `tests/golden/<module>.rs` with typed `#[derive(Deserialize)]` case structs, a `load()` helper, and one `#[test]` per function. Add `mod <module>;` to `tests/golden/main.rs`.

## Assertion helpers (in `tests/golden/main.rs`)

- `assert_f64_exact(label, expected, actual)` — bitwise comparison; reports hex bits on failure. Use for pure-math functions (julday, revjul).
- `assert_f64_eps(label, expected, actual, eps)` — epsilon comparison; reports diff magnitude. Use for iterative/convergent functions.

## Regenerating golden data

Requires the two C checkouts `../swisseph` (2.10.04) and `../swisseph3` (SE3 3.02.00: upstream
`main` at 2b19744, which is later than the tag `v3.02.00`):

```sh
tools/regen-golden.sh                    # all generators, each against its declared oracle
tools/regen-golden.sh houses eclipse     # or a subset
GOLDEN_ORACLE=se3 tools/regen-golden.sh calc_sweph   # triage only: override the declared oracle;
                                                     # never commit that output
```

The script builds each oracle's `libswe.a` out of tree in `target/golden-oracle/{se2,se3}`
(incremental; the checkouts are never modified) and applies
`tests/c-gen/swecl-test-hook-{se2,se3}.patch` there (`swi_test_eclipse_where_dcore`, needed by
`gen_eclipse`; one patch per oracle because the internal signatures differ, see "C oracles"). Generators run from
`tests/c-gen/` and read `swisseph-rs/ephe` (`../../ephe`); build/run logs go to
`/tmp/swisseph-rs-regen-golden/`.

**One ephe directory.** Rust tests read the same `swisseph-rs/ephe` through `ephe_dir()` in
`tests/golden/main.rs`. Unit tests, benches and `tools/bench_c` use `CARGO_MANIFEST_DIR/ephe`.
Don't point a test at `../swisseph/ephe` or `../swisseph3/ephe`: their `sefstars.txt` (SE2 4248-line
`alfCMa`, SE3 1601-line `alCMa`) are not the port's catalog. Its master copy is tracked as `sefstars.txt` in the
`ephemeris-data` repo: edit it there, then copy it to `ephe/` (`shipped_sefstars_matches_master`
checks this when that repo is checked out alongside).

Golden data files are checked into git so CI doesn't need the C toolchain. Regenerate when:
- Adding new test vectors or a new module
- The C library version changes (including an upstream pull into `../swisseph3`)
- An SE3 adoption task lands (flip its suites' oracle, see below)

**Oracle stamp.** Every JSON the script writes gets a row in
`tests/golden-data/oracle-commits.tsv`: file, oracle (`se2`/`se3`), and the commit of the checkout
its `libswe.a` was built from (`-dirty` if tracked top-level `.c`/`.h`/makefile differ from that
commit; untracked files are ignored). Commit the stamp with the JSON. After an upstream pull,
rows whose commit is not `git -C ../swisseph3 rev-parse --short=12 HEAD` are the suites still
generated against the old C. Regenerating with no arguments re-stamps everything. Since
swisseph-rs/251 the stamp shows `se2 255717a309b3-dirty`: that checkout carries the
`swi_test_eclipse_where_dcore` hook in its own `swecl.c`. It is the same code the patch adds, so
the output is identical either way.

Regeneration is deterministic: two runs against the same oracle commits give byte-identical JSON
(`gen_partial_files` writes its random `mkdtemp` dir as `<dir>` in `serr`). Any diff after a
regen therefore comes from a C change or a generator change.

## C oracles (swisseph-rs/219)

Upstream moved to SE3 (`../swisseph3`), which **removed Moshier** (`SEFLG_MOSEPH` is aliased to
`SEFLG_SWIEPH`). The port keeps Moshier, so there are two oracles:

| Oracle | C source | Used for |
|---|---|---|
| `se3` | `../swisseph3` (3.02.00, 2b19744) | default for everything without Moshier |
| `se2` | `../swisseph` (2.10.04 + fixes to 255717a) | Moshier, permanently; and Swiss/JPL suites whose SE3 semantics the port has not adopted yet |

**Internal C functions take the state since 3.01.00** (swisseph-rs/258). Upstream moved its globals
into `struct swe_data` and passes it as the first parameter of most `swi_*` and static functions. An
se3 generator that calls one passes `&swed` (the default context, declared in `sweph.h`; include it
after `swephexp.h`). Such a generator (precession, nutation, obliquity_bias, jpl_pleph,
fictitious_elements, heliacal_internals) does not compile against se2 or an SE3 before 3.01, so
`GOLDEN_ORACLE=se2` does not work on it. The public `swe_*` functions are unchanged.

Every generator (`tests/c-gen/gen_*.c`, `tools/golden_gen.c`) declares its oracle in a first-line
comment. A missing declaration is an error.

- `golden-oracle: se3`
- `golden-oracle: se2 moshier (<why>)` is permanent. The suite has Moshier cases (an SE3 run would
  silently put Swiss values in Moshier rows), Moshier/missing-file fallback semantics, or `.se1`
  file-selection semantics.
- `golden-oracle: se2 pending swisseph-rs/N[,M]` means the suite is known to fail against SE3
  until those tasks land. The task that lands last flips the line to `se3`, regenerates, and the
  tests must pass. **Don't loosen tolerances to absorb an SE3 diff.**
- `golden-oracle: split` plus a second line `golden-oracle-files: se3 | se2 pending ...` marks a
  generator with both Moshier and Swiss/JPL cases (swisseph-rs/240). See "Split generators".

### Split generators

A split generator includes `tests/c-gen/golden_split.h` and filters every case through
`gen_want(iflag)` (by the ephemeris bit) or whole sections through `gen_moshier()` /
`gen_files()`. `tools/regen-golden.sh` runs it twice:

| Run | Oracle | Output |
|---|---|---|
| `GEN_BACKENDS=moshier` | se2, always | `<name>.json` |
| `GEN_BACKENDS=files` | the `golden-oracle-files:` line | `<name>_files.json` |

The files half holds Swiss/JPL cases and cases that use no ephemeris at all. Both runs print the
same JSON shape. Cases and sections of the other half are left out, and an excluded section stays
an empty array.

- **`SEFLG_MOSEPH` is pinned to 4 in the header.** SE3 defines it as `SEFLG_SWIEPH` (2), which
  would make every Moshier case look Swiss in the files build. Include the header after
  `swephexp.h`.
- **Rust side.** `load_split(stem)` (array JSON) or `load_split_sections!(stem, Type; fields…)`
  (object JSON) concatenates the halves. Moshier cases use `se2_config()`. Swiss/JPL cases use
  `files_config(generator)`, which reads the same `golden-oracle-files:` line, so flipping it and
  regenerating also flips the test config. For se3 that config points at
  `ephe_se3_install_dir()`, a symlink tree with what C SE3 sees: `ephe/` without the
  `sepl/semo/seas*.se1` files, plus `ephe/se3/*.se3`.
- **Check a new split.** Run the files half under se2
  (`GOLDEN_ORACLE=se2 tools/regen-golden.sh <gen>`). The multiset of cases in both halves must then
  equal the pre-split JSON. A case that changes depends on C state left behind by the other half.
  Give it a fresh state (`swe_close()` + path per case) instead of accepting the new value.
  houses had two such sections (`ut_wrapper`, `speed_edges_ut`).

**SE3 ephemeris files.** SE3 does not read `sepl*/semo*/seas*.se1`. se3 runs set
`SE_EPHE_PATH=swisseph-rs/ephe:swisseph3/ephe`, so planets come from `.se3` (or the built-in
1200–2400 data) and stars/seorbel/asteroid files come from `swisseph-rs/ephe` first. Rust tests
of an se3 suite read the same files from `ephe/se3/` (copy `../swisseph3/ephe/sepl*.se3` there;
`ephe_se3_dir()` in `tests/golden/main.rs`); `se3_config()` is the default config reading them
through `ephe_se3_install_dir()`. The `.se3` data matches the DE441 `.se1` rebuilds
in `ephe/` except for the following, measured in `tests/golden/se3.rs` (swisseph-rs/220):
- The Moon lives in `sepl_*.se3`, whose start is the nominal 600-year boundary, while
  `semo_*.se1` starts ~9 days earlier. So the first-day file rule picks a different file for the
  Moon on the first day of a block (measured at 1800-01-01: 2.3e-12 AU). Every geocentric body
  inherits this through Earth = EMB − Moon. The osculating apogee amplifies it up to 1.5e-4°.
- `seplm42.se3` was replaced upstream after 3.02.00 (c9a4dbe) by a rebuilt file. Every body differs
  from `seplm42.se1` (planets ≤ 3.9e-6°). The old file ended before `seplm36.se3`'s tfstart + 1, so
  dates just before -3600 failed; copy the new one if your `ephe/se3/` is older (swisseph-rs/272).
- `seplm132.se3` was regenerated: every body differs from `seplm132.se1`, `tfend`s too.
- Chiron in `sepl_06.se3` and Pholus in `seplm30.se3` differ from the `seas` data.

Because `SE_EPHE_PATH` overrides every `swe_set_ephe_path()`, a se3 generator may only use
`"../../ephe"` or `NULL`. The script refuses anything else, unless the generator declares
`golden-se3-paths: own (<why>)`: then it manages `SE_EPHE_PATH` itself, unsetting it around its
own `swe_set_ephe_path` and restoring it after. `gen_ephemeris_fallback_se3.c` does this for its
empty-dir scenario (swisseph-rs/249).

**SE3 fallback errors (`ephemeris_fallback_se3`, swisseph-rs/249).** The se2 fallback suites'
inputs run against C SE3 in four scenarios: the full SE3 install, an empty dir, a missing JPL
file, and de200 out of range. Where C returns ERR the Rust test asserts a specific `Err` variant,
mapped from the scenario and C's `serr`:
- An empty dir without `embedded-ephe` has no Swiss source, so the error is
  `EphemerisNotAvailable` (`check_source_served`). C's built-in 1200-2400 data answers there, so
  those OK rows are skipped without the feature and compared with it.
- A declared numbered asteroid that is not installed fails `Ephemeris::new` with `FileNotFound`.
- An asteroid with no file for the date gives `EphemerisNotAvailable`. `asteroid_file_for` does
  not use `BeyondEphemerisLimits`, because the 2.10.04 Moshier redo keys on that variant.
- A missing JPL file gives `EphemerisNotAvailable`. The port rejects a missing `jpl_filename` at
  construction, so the test models this as a Swiss config with a JPLEPH request.
- Dates outside a file, the JPL range, the mean node range or the D56 range give
  `BeyondEphemerisLimits`.

One flag deviation is deliberate. For the barycentric Sun with the JPL file missing, C computes
Swiss but keeps JPLEPH in retflag: the open failure jumps to `sweph_sbar` without clearing it.
The port reports SWIEPH, the source it actually used.

**No-oracle combinations.** Moshier combined with an SE3-only pipeline change has no C oracle.
Examples: Moshier + `VondrakOwen` precession, Moshier + the SE3 apparent-speed terms. These are
verified compositionally: the Moshier raw backend against 2.10.04, and the pipeline against SE3
on Swiss files. Each adoption task records which semantics the Moshier path keeps. The SE3
apparent-speed terms (swisseph-rs/229) are shared by Moshier; `moshier_se3_speeds.rs` checks
that the SE2→SE3 change of every speed component is the same on Moshier as on Swiss (≤ 5e-8
°/day, against changes of 3e-6–1.5e-5).

**Do not port SE3 bug D14.** `swi_approx_jplhor` reads past `dcor_ra_jpl` for ~2012–2013 under
`JPLHOR_APPROX`. Exclude that window from any SE3 golden comparison.

**se2 suites pin the 2.10.04 model defaults.** SE3 changed `AstroModels::default()` (precession
VondrakOwen, swisseph-rs/222), so an se2-oracle suite builds its config from `se2_config()` /
`se2_astro_models()` in `tests/golden/main.rs`, never from the defaults. A suite flipped to se3
goes back to the defaults. Before 0 CE and after 4000 CE the two precession defaults differ by up
to ~237".

**se2 suites pin 2.10.04 semantics too (`Se2Semantics`).** An SE3 change that is a semantic rule
rather than a model choice gets a transitional switch in the `#[doc(hidden)]`
`EphemerisConfig::se2_semantics` (`swisseph::Se2Semantics`, all `false` = SE3). `se2_config()`
turns every switch on, so se2-pinned suites that touch the changed path keep passing after the
SE3 task lands. The landing task proves the SE3 side in its own se3 suite, restricted to cases no
other pending task affects (e.g. `gen_helctr_aberr.c` for 223). Switches so far:
`helctr_noaberr` (swisseph-rs/223: SE2 forced `NOABERR` for every `HELCTR` body);
`fixstar_numeric_dist_speed` (swisseph-rs/224: SE2 fixed-star distance speed from numerical
differences, se3 suite `gen_fixstar_dist_speed.c`); `acos_angles` (swisseph-rs/225: SE2 small
angles as `acos` of the dot product, se3 suite `gen_vec_angle.c`); `deltat_table_2033`
(swisseph-rs/226: SE2 delta T table to 2033, se3 suite `gen_deltat_se3.c`); `apparent_speeds`
(swisseph-rs/229: SE2 light-time speed step, aberration speed, no obliquity rate, longitude-only
precession speed; se3 suites jpl_denum, asteroid_numbered, fixstar_dist_speed); `moon_light_time`
(swisseph-rs/230: SE2 single-pass Moon light-time, no t-rounding correction, no `1 - d(dt)/dt`
speed factor, and the Earth's segment step of D68; se3 suites moon_segment_boundary, jpl_moon_edge, calc_helctr and pctr files halves, helctr_aberr Moon rows);
`speed3` (swisseph-rs/231); `topo_observer` and `earth_ellipsoid` (swisseph-rs/232: SE2 observer
with mean sidereal time on the mean equator and no frame bias, and the 2.10.04 Earth radius and
flattening; se3 suites asteroid, plmoon, azalt, heliacal_internals and the calc_topo, heliacal and
pheno files halves); `nodes_apsides` (swisseph-rs/233: SE2 mean node/apogee correction table,
`nod_aps` without the D25-D28 and D63 fixes and with the `nod_aps_after_calc` obliquity leak, no
equatorial obliquity rate on the true node, intp apsides light-time skipping x; se3 suites
nodes_se3 and the nodaps, truenode and intp_apsides files halves); `eclipses` (swisseph-rs/234:
SE2 full lunar radius for the umbra, `attr[8] = attr[0]`, two-pass `eclipse_where` place, Earth
radius 6378140 m, limb-angle maxima in the glob/occultation/lunar searches, single-type
`ifltype` normalisation; se3 suite: the eclipse files half, every section run on Swiss plus the
files-only `sol_glob_ifltype`, `sol_at_max`, `occ_at_max`); `builtin_sgra_fk5` (swisseph-rs/237:
SE2 built-in ",SgrA*" record in FK5 epoch 2000, D49; se3 suites fixstar_dist_speed and the fixstar
and fixstar_ayanamsa files halves); `utc_ut1_after_table` (swisseph-rs/238: SE2 UTC treated as
UT1 after the leap-second table once ΔT − nleap − 32.184 s ≥ 1 s, D23, read by the `date`
UTC functions through `DeltaT::utc_ut1_after_table`; se3 suite deltat_se3);
`heliacal_fast_rise_set` (swisseph-rs/267: SE2 fast rise/set of planets below 63° latitude in the
heliacal functions, D66; se3 suites heliacal_internals and the heliacal files half). Every remaining
se2 pin is a permanent Moshier pin, so the switches stay (swisseph-rs/228). A pinned suite must use `se2_config()`, not
`EphemerisConfig::default()`. A suite built from the defaults silently gets SE3 semantics
against se2 data. asteroid and plmoon did that until 223, jpl_denum and partial_files until 224, ten more
suites (calc, ayanamsa_calc, crossings, calc_sweph, …) and the Moshier tests of asteroid and
plmoon until 229, fixstar_ayanamsa until 237.

### Triage of the SE3 regeneration (2026-12-07)

Method: each generator was run against SE3 and its JSON swapped in alone, then the golden tests
were run. SE2→SE3 C changes are catalogued in `docs/c-ref-se3-delta.md` (D1–D59; most are
UNDOCUMENTED in §29.3).

| Outcome | Suites |
|---|---|
| se3, pass unchanged | date, math, fixstar_lookup, jpl_header, jpl_pleph, nutation, obliquity_bias, precession, se1_header, split_deg, tfend_edge |
| se3, flipped by its task | ayanamsa_horizons_se3 (277, new) · ephemeris_fallback_se3 (249, new) · nodes_se3 (233, new) · asteroid, plmoon, azalt, heliacal_internals (232) · sweph_eval (220: reads `ephe/se3`; the 1800-01-01 Moon case moved to `sepl_12.se3`) · fictitious_elements (222) · sidereal_time (226) · jpl_denum, asteroid_numbered (229) · jpl_moon_edge (230) · calc_sweph, calc_jpl, file_boundary, fixstar_aya_boundary (231) · utilities (238; adds negative centiseconds) |
| se2 moshier | 13 Moshier-only generators (calc, calc_models, deltat_file, mean_elements, ayanamsa, ayanamsa_calc, corrections, cross, asteroid_moseph, plmoon_moseph, moshier_*); 5 fallback suites + partial_files/partial_install (239, 220; incl. speed3_edge) |
| split, files half se3 | fixstar, fixstar_ayanamsa (237; the ayanamsa files half is new, Swiss only) · riseset (Eros) · orbit · deltat (226; the -1 sentinel's tidal acceleration is the same in SE3) · calc_helctr, pctr (230) · calc_topo, heliacal, pheno (232) · truenode, nodaps, intp_apsides (233) · eclipse (234; files half now runs every section on Swiss) · houses (236) · fictitious (241; upstream fixed D59) |

Re-attributed when 222 landed, by C probes against both oracles' `libswe.a` with model 9 forced
in SE3. jpl_moon_edge: SE3 with model 9 still moves the apparent Moon by 2.5e-7° at the DE441
start, while TRUEPOS|NOABERR is unchanged, so the cause is D4 Moon light-time (230).
sidereal_time: SE3 with model 9 equals SE2 before 0 CE, and the ΔT values differ after 2000, so
the cause is 226.

Re-attributed when 229 landed, by running every suite still pinned on 229 against SE3 with
the 229 terms on: whatever still failed was grouped by body and flags. calc_sweph, calc_jpl and
file_boundary fail only on the Moon (230) and SPEED3 (231; the first triage missed SPEED3).
fixstar_aya_boundary fails the same way. asteroid and plmoon fail only on TOPOCTR cases (232).
pctr fails only for ipl = Moon (D5, 230), and the non-Moon cases match at 1e-12.
calc_helctr fails only on the Moon, and fixstar only on SgrA* (D49). truenode's ECL_T0 sidereal
speeds come from D29 (233) through x2000, not from D13. fictitious matches SE3 in full,
including the D59 bug, but the port keeps the 2.10.04 step for HELCTR until 241 decides.
Upstream fixed D59 before 241 (see D59 in `docs/c-ref-se3-delta.md`).

Re-attributed when 230 landed, the same way. calc_sweph, calc_jpl, file_boundary and
fixstar_aya_boundary fail only on SPEED3 cases (231), every body. calc_topo fails on every body
under TOPOCTR (232); heliacal and heliacal_internals still fail on Moon cases, attributed to the
topocentric observer (232) but not separable until it lands. pheno went from 24 failing
SWIEPH Moon values to 8: horizontal parallax off by 6.3e-8 relative, the WGS84 Earth-radius ratio
(D11, 232), and apparent magnitude off by 1.4e-7, not yet attributed. Every 230 suite fails with
D4-D6 switched off.

When 232 (D9-D11, D46) landed, asteroid, plmoon, azalt, heliacal_internals and the calc_topo,
heliacal and pheno files halves flipped to se3 and pass in full, TOPOCTR speeds included. The Moon
cases of heliacal and heliacal_internals were the observer, not D4 with the topo xobs. pheno's
unattributed Moon magnitude (1.4e-7) was D11 too: `5 log10(r_sun r_moon / EARTH_RADIUS)`. Its
files half has Saturn cases, but none near a ring-plane crossing, where D41 acts (235 has to add
one). intp_apsides'
TOPOCTR rows fail exactly like its geocentric rows (D30, 233).

Generators that `#include` a C source for its statics must include it by bare name
(`#include "swehel.c"`): `-I"$lib"` resolves it to the oracle's copy. heliacal_internals and
fictitious_elements included `../../../swisseph/*.c`, always SE2, so heliacal_internals stayed
SE2 data under the se3 line. fictitious_elements, se3 since 222, compiled SE2 `swemplan.c` and
`sweph.h` against SE3's `libswe.a`, so its `xearth`/`xsun` inputs read SE3's `swed` through the
SE2 struct layout (`xearth == xsun` in the old data). They are test inputs, so the test passed
either way.

When 231 (D8) landed, calc_sweph, calc_jpl, file_boundary and fixstar_aya_boundary flipped to
se3 and pass in full. The flip also surfaced a library bug: `get_ayanamsa_ex` with a star-based
mode evaluated an unused speed sample at `jd - 0.001`, failing within 0.001 d after the first
SE3 file starts (C evaluates only at `jd`).

The split suites' files halves (swisseph-rs/240) were measured: each was run under both oracles
and the outputs diffed per case group, then attributed to catalogue items. One diff had no
catalogue item: fictitious HELCTR|SPEED speeds (Vulcan 19.947 → 19.221 °/d), an SE3 bug now
catalogued as D59 (swisseph-rs/241). Two splits caught 2.10.04 generator data that depended on
the order of sections (houses, above).

## Current coverage

| Module | Functions | Cases | Comparison |
|--------|-----------|-------|------------|
| date   | julday, revjul, date_conversion, day_of_week | 292 | bitwise-exact |

## Debugging FP fidelity failures

When golden tests fail for a multi-step pipeline, **measure before reasoning**:

1. **Instrument, don't theorize.** Write a C program (or add fprintf to the C source) that dumps intermediate values at each pipeline stage. Add matching Rust prints. Diff the output. The divergence point tells you exactly where to look. Reasoning about FP behavior from a ref doc or pseudocode is unreliable — evaluation order, `+=` semantics, and multiplication grouping are invisible at that level.

2. **Binary-search the pipeline.** For a chain like backend → light-time → velocity → aberration → deflection, compare intermediate values stage-by-stage rather than staring at final output. If positions match but velocities don't, the bug is in the velocity computation, not the position path.

3. **Known FP pitfalls when porting C to Rust:**
   - `l += a + b + c` ≠ C's `L = L + a + b + c` — different accumulation order (see codebase-map.md FP notes)
   - `2.0 * x * K` ≠ `2.0 * K * x` — multiplication is commutative but not associative with surrounding operations
   - Missing intermediate normalizations (C's `swe_degnorm` before radians conversion)
   - C global state reuse (e.g., `swed.oec` cached from a prior call, used for both main and backward-difference computations)

4. **Read the actual C source for FP work.** The C ref docs capture algorithm structure, not character-level evaluation order. For fidelity debugging, the ref doc is the wrong tool — read the `.c` file directly (or have an agent read it and report the exact expression structure).

5. **SPEED3 amplifies position noise.** SE3's `calc_speed` returns the central difference `(x2 - x0) / 2` over the representable half step `((t + dt) - (t - dt)) / 2` (D8); a position error ε per sample moves the speed by up to `ε/dt`. SE 2.10.04 (`Se2Semantics::speed3`, still used by the se2 Moshier suites incl. speed3_edge) returned the parabola's derivative at `t+dt`, `(x0 + x2 - 2*x1 + (x2 - x0)/2) / dt`, with gain up to `~4*ε/dt`. For the Moon (`dt = 5e-5`) that SE2 gain is 8e4, so 1.5e-12° of per-sample noise (about 26 ulp at 346°, well inside the 1e-10 position bound) becomes 1.2e-7°/day. Measured at Moshier jd 2378496.3 (swisseph-rs/183): the Rust samples differ from C's by +1.58e-12 (t-dt), +1.42e-12 (t+dt) and -1.53e-12 (t), which predicts a 1.196e-7 speed gap against the observed 1.188e-7. Do not chase a Moon SPEED3 speed gap below ~2e-7 (SE2) / ~5e-8 (SE3) unless the per-sample positions differ by more than ~1e-11. Measure the three samples first.

## Deferred

- (none: `utc_to_jd` / `jdet_to_utc` / `jdut1_to_utc` are covered by `deltat_se3`, swisseph-rs/226, 238.)

## Edge case coverage strategy

Cases are curated to hit every code branch rather than brute-force sweeps:
- Negative years, year 0, far past/future (-5000 to +5000)
- Gregorian/Julian calendar switch (Oct 1582)
- Century correction for negative years (the `u/100 == floor(u/100)` branch in julday)
- Leap year boundaries (2000, 1900, 1600, -4)
- Month < 3 / >= 3 paths
- revjul Gregorian correction boundary (JD 1830691.5)
- Invalid dates for date_conversion (Feb 30, Gregorian gap, month 13)
