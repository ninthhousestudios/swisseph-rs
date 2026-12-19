<c_source_budget>
## When to use what

| Phase | Source | Why |
|---|---|---|
| **Planning / implementation** | `docs/c-ref-{module}.md` | Algorithm structure, coefficients, loop logic — everything needed to write the Rust port without re-reading the C |
| **High-level function discovery** | `../swisseph/claude/catalogue-{public,internal}.md` | Finding which C functions exist and what they do |
| **Golden test failures — algorithm bugs** | C source directly | Ref docs capture structure but omit details like global state interactions, implicit zeroing, which struct fields are actually populated at a given call site. When the test failure is a logic/algorithm bug (errors > ~1e-8), read the C source — the ref doc's abstraction hides exactly the details you need. |
| **Golden test failures — FP fidelity** | C source directly | Ref docs don't capture expression evaluation order (`+=` vs `= x +`, multiplication grouping). See `docs/golden-testing.md` § "Debugging FP fidelity failures". |

## Ref doc creation

Do not read the C source (`../swisseph/`) directly during planning or implementation.
For each module being ported, a C reference doc exists at `docs/c-ref-{module}.md`.

If no C ref doc exists for the module you're working on, launch a single dedicated agent
(model: sonnet) to read the C source and produce the ref doc. The agent writes
`docs/c-ref-{module}.md`; the planning/implementation agent never touches the C files. This
isolates the 50-80k tokens of C reading into a disposable context. Brief the agent to:
- The ref doc agent must NOT spawn subagents — it does all reading and writing itself
  in one context (catalogue lookup, C source reading, doc writing)
- Extract: algorithm structure, coefficients/tables, loop logic, unit conversions,
  boundary handling, line numbers for traceability
- Follow the format of an existing sibling ref doc (point it at e.g. `docs/c-ref-nutation.md`)

## The key lesson

Ref docs are a **planning and implementation** tool. They save you from re-reading 50k tokens
of C to understand an algorithm's structure. But they are an abstraction, and abstractions hide
details. When debugging golden test failures, the hidden details (global state, implicit zeros,
expression order, which fields are populated when) are often the exact cause. Don't reason from
the ref doc about what the C "should" do — read the C and see what it actually does.
</c_source_budget>

<codebase_map>
`docs/codebase-map.md` — module layout, key types with line numbers, golden test patterns,
insertion points. Read this file BEFORE launching any exploration agents or broad codebase
searches. It exists to prevent expensive exploration sweeps. Agents that skip it and re-discover
what the map already documents are wasting tokens. Update after landing new modules.
</codebase_map>

<architecture>
## Stateless Design
- `Ephemeris` holds only read-only configuration. No mutable cache, no internal state.
- All methods on `Ephemeris` take `&self`, never `&mut self`.
- The calculation pipeline is pure: inputs → math → output, no side effects.

## API Patterns
- All C integer-to-enum conversions use `TryFrom`. Never transmute or cast blindly.
- Error handling via `Error` enum. No string buffer passing patterns from C.
- Warning/fallback signaling via `CalcResult.flags_used` — compare requested vs used flags. No separate `Warning` type.
- Construction via `EphemerisConfig` struct with `Default`. No builder pattern.

## Module Structure
- Module tree mirrors C file structure. New functionality goes in the corresponding module.
- Three ephemeris backends (`moshier/`, `jpl.rs`, `sweph_file.rs`) are independent — no cross-dependencies. Enforced by sutra `forbidden_dep` constraints.
- Application modules (`houses`, `eclipse`, `phenomena`, etc.) go through `calc.rs`, not directly to backends.
</architecture>

<process>
- Moshier backend first (self-contained, no file I/O). File backends after core pipeline.
- Each arc phase: study the C source → implement in Rust → verify against C `swetest` golden data.
- Numerical fidelity is non-negotiable. Every phase includes golden-data comparison tests.
</process>

<testing>
- Golden data harness: `docs/golden-testing.md` — how to add tests for new modules, regenerate data, assertion patterns.
- Every module must have golden-data differential tests against the C library. Bitwise-exact for pure math, epsilon for iterative functions.
</testing>

<swetest_scope>
## swetest is a probe, not a target
The goal is a correct library. Byte-for-byte equality between Rust swetest and C swetest is
NOT a goal. C swetest output mixes three things: CLI formatting, C's own quirks/bugs, and
library values (sometimes contaminated by libswe's global caches — see `<stateless_tolerance>`).
Only the last one matters.

- A swetest-vs-C diff becomes a task only after it reproduces as a failing **library-level**
  golden test (or a minimal libswe C probe vs a direct library call). If it doesn't reproduce
  there, it's CLI behaviour: note it if interesting, don't file it.
- Tasks filed from swetest diffs state the library function and the library-level repro, not
  the swetest command line. Don't tag them `swetest`.
- Do not spend effort matching C swetest row formats, option quirks, or C bugs in the CLI.
- swetest reports every library error it discards on **stderr** (`swetest/src/liberr.rs`);
  stdout stays C-comparable. When sweeping, read stderr: a `swetest: library error in ...` line
  next to a blank/zero column is a library failure, not a formatting diff. New library calls in
  swetest that discard an `Err` must go through `LibResult::lib_ok` (or `lib_ok_or_rejected`
  where C rejects the same body class), never a bare `.ok()` / `if let Ok`.
</swetest_scope>

<stateless_tolerance>
## Stateless vs Stateful: Known Precision Boundaries

The C Swiss Ephemeris uses global mutable state (cached planetary positions, open file handles)
that subtly affects intermediate computations. Our stateless Rust port produces slightly different
results in two specific areas. These are NOT bugs — they are inherent consequences of stateless
architecture and are astronomically negligible.

### 1. Deflection speed (< 0.06 milliarcseconds)
The C `swi_deflect_light` reads the Sun's position from a global cache (`psdp->x`) populated
earlier in the same `swe_calc` call. The stateless Rust version constructs the deflection
geometry from explicitly-passed parameters. The resulting speed values differ by up to ~1e-7
degrees/day (0.06 mas) — roughly 500,000x below any practical astrological significance.

No golden suite relies on this 1e-7 deflection tolerance any more (swisseph-rs/290 measured each
one and tightened it). The 1e-7-class speed tolerances that remain have mechanisms of their own:
Moshier SPEED3 parabola amplification (`calc`, `calc_topo` Moshier Moon, `partial_files`/
`partial_install` Moshier SPEED3, `ayanamsa_calc` speed3), Moshier asteroid/fictitious
(`asteroid`, `fictitious`, `jpl_moshier_fallback`), and the sidereal x2000 projection
(`mean_elements`). Swiss/JPL/fixstar speeds hold to 1e-10, except the cases with a named
mechanism: §3 osculating node/apogee, the C mixed-state Moshier redo in the `partial_install`/
`speed3_edge` first-day window (2e-8 / 3e-8), stale JPL Sun deflection after a light-time
fallback (`jpl_moshier_fallback`, 2e-8), and SPEED3 1-2 ulp amplification (`fixstar_aya_boundary`, 2e-9).

**Not a stateless artifact for planets, asteroids and fictitious bodies on Swiss/JPL.** The ~2e-8
deg/day residual there was a port bug: C's `swi_deflect_light` retards the Sun by the light-time
(`xsun = sunbary - dt * sunbary'`) for Swiss/JPL, and `apparent_planet`/`apparent_fictitious`
skipped it. With `deflect_light_sun_retarded` they match C SE3 bit for bit; `calc_sweph`,
`calc_jpl`, `file_boundary`, `asteroid` and `fictitious` hold speeds to 1e-10 (swisseph-rs/289,
same fix as pctr in swisseph-rs/201). A new deflection speed residual on those paths is a bug.

### 2. SE1 file boundaries — no longer a boundary (resolved by C 2.10.04)
C 2.10.04 chooses the file for every evaluation of one `swe_calc` by the calc date plus a
first-day rule, and is history-independent. `find_file_for_jd(files, body, jd, jd_calc)` ports
that as a pure function, so file-boundary epochs (incl. SPEED3) match C at standard tolerances
(`tests/golden/file_boundary.rs`, every 600-yr boundary, no `swe_close` between C cases).
Do not reintroduce a boundary tolerance: a boundary failure is a selection bug. (swisseph-rs/168)

### 3. Osculating node/apogee SPEED with the Moshier backend (< 4e-6 deg/day)
`Body::TrueNode`/`Body::OscuApogee` (C `lunar_osc_elem`) build their speed from a central
difference of the node/apogee POSITION over the wide 0.1-day Moshier interval (`NODE_CALC_INTV_MOSH`;
the Swiss/JPL backends use 1e-4 days). C's off-center samples read its
GLOBAL obliquity/nutation cache, which rounds slightly differently than a clean per-epoch
recomputation — so C's own node speed does not even match a finite difference of C's own node
POSITIONS (verified: at jd=2305447.5 C's internal ecliptic-cartesian node speed is -3.36864e-6 vs
-3.36877e-6 from differencing its own standalone positions). Stateless Rust recomputes obliquity/
nutation fresh and consistently, matching C's node/apogee POSITIONS bit-for-bit (1e-9) but differing
on the Moshier SPEED by up to ~3.6e-6 deg/day (≈0.013"/day — astronomically negligible).

The Swiss/JPL backends carry the same effect at their 1e-4-day interval. At J2000 C's
OscuApogee speed is 3.06e-9 off a central difference of C's own cold positions, and at jd 2378526.5
it is 4.12e-8 off. Rust equals the cold difference in both cases (C probe, swisseph-rs/290). The node
stays under 4e-10. The apogee is the sensitive one.

Golden test tolerances: Moshier node/apogee speeds 5e-6. Swiss speeds are 5e-9 in `truenode` and
`ephemeris_fallback_se3`, 5e-8 in `partial_files`, 1e-9 in `jpl_moshier_fallback`.
All positions 1e-9. (swisseph-rs/84)

### 4. `swe_nod_aps` + SPEED after a JPL Horizons `swe_calc` (C-only, not a library tolerance)
`swe_nod_aps` strips JPLHOR/JPLHOR_APPROX/DPSIDEPS_1980 (swecl.c:5121), so with a cold cache its
result does not depend on them. Rust `nod_aps` matches that cold C call at the standard
osculating tolerances (`tests/golden/nodaps.rs::oscu_speed_jplhor_approx_pre1962_cold`). The C
sequence `swe_calc(te, ipl, JPLHOR|SPEED)` then `swe_nod_aps(te, ...|SPEED)` (what swetest
`-fFS -jplhor` runs) reuses the cached Horizons nutation (`swed.nut`, keyed by date, recomputed
only if it lacks speed). The measured C-vs-cold gap is up to ~2.2e-5 deg on the points across
1600-2000 for every body, up to 7.4e-4 deg on a low-inclination node (Uranus, J2000; the frame
tilt gets amplified by 1/sin i), and up to 2.6e-4 deg/day in speed. A prior calc without SPEED,
or with NONUT, gives no leak. `nod_aps_after_calc` emulates only the non-SPEED obliquity leak
(swisseph-rs/207). Do not extend it to SPEED, and do not file swetest diffs of this shape.
(swisseph-rs/209)
**SE3 removed the leak (D15, swisseph-rs/233):** it resets the obliquity/nutation caches when
the JPLHOR bits change, so `swe_calc` + `swe_nod_aps` equals the cold call, SPEED included
(`tests/golden/nodes_se3.rs::golden_nodes_se3_after_calc`). Everything above is the SE 2.10.04
behaviour: `nod_aps_after_calc` emulates it only under `Se2Semantics::nodes_apsides`, and
equals `nod_aps` otherwise.

### Do not chase sub-milliarcsecond deflection speed differences
Four debugging sessions were spent on swisseph-rs/41 trying to exactly match C's deflection
speed output. The root cause is that C's global state produces a slightly different geometric
construction than stateless Rust. The difference is astronomically meaningless. Accept the
1e-7 tolerance and move on. (See task swisseph-rs/41 execution_record for full post-mortem.)
</stateless_tolerance>

<c_source_reference>
- Original C repo: `../swisseph/`
- C catalogues: `../swisseph/claude/catalogue-{public,internal}.md`
- C reference docs: `docs/c-ref-*.md` (per-module porting references — use these, not the raw C)
- Ephemeris data: `ephe/` (in this repo; tests read it via `ephe_dir()`)
- C test suite: `../swisseph/setest/`
</c_source_reference>
