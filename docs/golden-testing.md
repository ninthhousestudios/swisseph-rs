# Golden Data Testing Harness

Differential tests that assert our Rust output matches the C Swiss Ephemeris library bitwise-exactly (or within epsilon for iterative functions).

## How it works

1. A C program (`tools/golden_gen.c`) links against `../swisseph/libswe.a` and calls C functions with curated edge-case inputs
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
3. **Rust side**: add `tests/golden/<module>.rs` with typed `#[derive(Deserialize)]` case structs, a `load()` helper, and one `#[test]` per function. Add `mod <module>;` to `tests/golden/main.rs`.

## Assertion helpers (in `tests/golden/main.rs`)

- `assert_f64_exact(label, expected, actual)` — bitwise comparison; reports hex bits on failure. Use for pure-math functions (julday, revjul).
- `assert_f64_eps(label, expected, actual, eps)` — epsilon comparison; reports diff magnitude. Use for iterative/convergent functions.

## Regenerating golden data

Requires the C library built at `../swisseph/`:

```sh
cd ../swisseph && git apply ../swisseph-rs/tests/c-gen/swecl-test-hook.patch && make libswe.a
cd ../swisseph-rs && tools/regen-golden.sh            # all generators
tools/regen-golden.sh houses eclipse                  # or a subset
```

`swecl-test-hook.patch` adds `swi_test_eclipse_where_dcore` (needed by `gen_eclipse`); the
script refuses to run without it. Generators run from `tests/c-gen/` and read
`swisseph-rs/ephe` (`../../ephe`); build/run logs go to `/tmp/swisseph-rs-regen-golden/`.

**One ephe directory.** Rust tests read the same `swisseph-rs/ephe` through `ephe_dir()` in
`tests/golden/main.rs`. Unit tests, benches and `tools/bench_c` use `CARGO_MANIFEST_DIR/ephe`.
Don't point a test at `../swisseph/ephe`: its upstream `sefstars.txt` (~1600-line `alCMa`) is
not the port's 4248-line `alfCMa` catalog.

Current oracle: upstream C v2.10.04 (+ post-tag sweph.c fixes up to 6cf69dd).

Golden data files are checked into git so CI doesn't need the C toolchain. Regenerate when:
- Adding new test vectors or a new module
- The C library version changes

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

5. **SPEED3 amplifies position noise.** C's `calc_speed` returns the parabola's derivative at `t+dt`, `(x0 + x2 - 2*x1 + (x2 - x0)/2) / dt`. A position error ε per sample can move the speed by up to `~4*ε/dt`. For the Moon (`dt = 5e-5`) that is a gain of 8e4, so 1.5e-12° of per-sample noise (about 26 ulp at 346°, well inside the 1e-10 position bound) becomes 1.2e-7°/day. Measured at Moshier jd 2378496.3 (swisseph-rs/183): the Rust samples differ from C's by +1.58e-12 (t-dt), +1.42e-12 (t+dt) and -1.53e-12 (t), which predicts a 1.196e-7 speed gap against the observed 1.188e-7. Do not chase a Moon SPEED3 speed gap below ~2e-7 unless the per-sample positions differ by more than ~1e-11. Measure the three samples first.

## Deferred

- `utc_to_jd` / `jdet_to_utc` — these depend on a `DeltaT` provider. Golden testing deferred until our delta-T implementation matches the C library's `swe_deltat`. The JSON structure and Rust test stubs will be added at that point.

## Edge case coverage strategy

Cases are curated to hit every code branch rather than brute-force sweeps:
- Negative years, year 0, far past/future (-5000 to +5000)
- Gregorian/Julian calendar switch (Oct 1582)
- Century correction for negative years (the `u/100 == floor(u/100)` branch in julday)
- Leap year boundaries (2000, 1900, 1600, -4)
- Month < 3 / >= 3 paths
- revjul Gregorian correction boundary (JD 1830691.5)
- Invalid dates for date_conversion (Feb 30, Gregorian gap, month 13)
