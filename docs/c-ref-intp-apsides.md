# C Reference: Interpolated Lunar Apsides — swemmoon.c / sweph.c (`SE_INTP_APOG`=21, `SE_INTP_PERG`=22)

Verified against C 2.10.04 by the swisseph-rs/195 golden tests (852 cases, 1e-12).
One correction found: the TOPOCTR row of the flags table (now fixed). Also note `swecalc` rejects
BARYCTR with a requested MOSEPH before dispatch (sweph.c:660), so the zero return is Swiss/JPL only.

Porting reference for the "interpolated" (a.k.a. "natural"/"true Moshier") lunar apogee and perigee.
Read this instead of the C source. C version 2.10.04.

The idea: instead of osculating elements, search for the mean anomaly `MP` at which the Moshier
Moon's *distance* is extremal (apogee: max, perigee: min), by iterated parabolic interpolation over
`MP`, re-evaluating the full Moshier lunar series (`moon1..moon4`) each time. The resulting
ecliptic-of-date polar position (lon, lat, dist) at the extremum is the apsis. Speed comes from
three such apsides 0.1 d apart. **Always Moshier-based, regardless of the requested ephemeris flag.**

---

## Function Map

| C function | Location | Port? |
|---|---|---|
| dispatch `ipl == SE_INTP_APOG` / `SE_INTP_PERG` in `swecalc` | sweph.c:1007-1058 | Yes — wiring in `Ephemeris::calc` |
| `intp_apsides` (static) | sweph.c:5879-6030 | Yes — samples, speed, light-time, output frames |
| `swi_intp_apsides` | swemmoon.c:1854-1913 | Yes — the extremum search (new, in `src/moshier/moon.rs`) |
| `mean_elements` | swemmoon.c:1763-1818 | SHARED — already ported (`moshier::moon::mean_elements`) |
| `mean_elements_pl` | swemmoon.c:1820-1850 | SHARED — already ported (`mean_elements_pl`, private) |
| `moon1`/`moon2`/`moon3`/`moon4` | swemmoon.c:1182-1364 / 1367-1442 / 1444-1454 / 1458-1464 | SHARED — already ported (private) |
| `mods3600` | swemmoon.c:1734-1740 | SHARED — `crate::math::mods3600` |
| `swe_difrad2n` | swephlib.c:4009 | `crate::math::diff_radians` |
| `jd_and_date` | sweph.c:2237-2258 | Needed for the range-error text (no Rust equivalent found; see Error text) |
| `swi_nutate`, `swi_precess`, `swi_precess_speed`, `swi_trop_ra2sid_lon[_sosy]`, `swi_get_ayanamsa_with_speed` | sweph.c / sweph.c / swephlib.c | Reuse existing Rust equivalents (see Output pipeline) |

No new coefficient tables: the interpolation search uses ONLY the existing Moshier Moon tables
(`LR`, `MB`, `LRT`, `BT`, `LRT2`, `BT2`, `z[]` — the non-`MOSH_MOON_200` `z[]` at swemmoon.c:284; the
C build does NOT define `MOSH_MOON_200`). All already in `src/moshier/moon_tables.rs`.

---

## Constants

| Constant | Value | Where |
|---|---|---|
| `MOSHLUEPH_START` | `625000.5` | sweph.h:222 (the `-225000.5`/`3600000.5` pair at sweph.h:231-232 is inside a `/* */` comment — NOT active) |
| `MOSHLUEPH_END` | `2818000.5` | sweph.h:223 |
| `speed_intv` | `0.1` (days) | `intp_apsides` local, sweph.c:5885. Equals `NODE_CALC_INTV_MOSH`, but is a hardcoded literal here. |
| `dd` (initial search step) | `18000.0` (arcsec of MP) | swemmoon.c:1893 |
| `zMP` | `27.55454988` | swemmoon.c:1858 |
| `fNF` | `27.212220817/zMP` | swemmoon.c:1859 |
| `fD`  | `29.530588835/zMP` | 1860 |
| `fLP` | `27.321582/zMP` | 1861 |
| `fM`  | `365.2596359/zMP` | 1862 |
| `fVe` | `224.7008001/zMP` | 1863 |
| `fEa` | `365.2563629/zMP` | 1864 |
| `fMa` | `686.9798519/zMP` | 1865 |
| `fJu` | `4332.589348/zMP` | 1866 |
| `fSa` | `10759.22722/zMP` | 1867 |
| `niter` | PERG: `5`, APOG: `4` | swemmoon.c:1891-1892 (outer loop runs `iii = 0..=niter`, i.e. 6 resp. 5 passes) |
| target `MP` | PERG: `0.0`, APOG: `648000.0` (arcsec = 180 deg) | swemmoon.c:1891-1892 |
| `SEI_INTP_APOG` / `SEI_INTP_PERG` | `4` / `5` (internal indices into `nddat[SEI_NNODE_ETC=6]`) | sweph.h:160-161, 163 |
| `SE_NAME_INTP_APOG` / `_PERG` | `"intp. Apogee"` / `"intp. Perigee"` | sweph.h:93-94 (Rust already has these in `context.rs:3977`) |

The `f*` factors are the ratios of each body's sidereal period to the anomalistic month; they convert a
shift of `dd` arcsec in `MP` into the corresponding shift of the other mean arguments (they move
proportionally slower/faster). They are the literal quotients above; compute as written.

---

## Part A — Dispatch in `swecalc` (sweph.c:1007-1058)

Identical for APOG and PERG apart from the slot/index:

```c
} else if (ipl == SE_INTP_APOG) {
    if ((iflag & SEFLG_HELCTR) || (iflag & SEFLG_BARYCTR)) {
      /* heliocentric/barycentric lunar apogee not allowed */
      for (i = 0; i < 24; i++) x[i] = 0;
      return iflag;                       /* NOT ERR: zeros + flags, no serr */
    }
    if (tjd < MOSHLUEPH_START || tjd > MOSHLUEPH_END) {
      for (i = 0; i < 24; i++) x[i] = 0;
      if (serr != NULL) {
        char sd0[60], sd1[60], sd2[60];
        sprintf(serr, "interpolated apsides not available at %s; restricted to %s - %s",
                jd_and_date(tjd, sd0), jd_and_date(MOSHLUEPH_START, sd1), jd_and_date(MOSHLUEPH_END, sd2));
      }
      return ERR;
    }
    ndp = &swed.nddat[SEI_INTP_APOG];
    xp = ndp->xreturn;
    retc = intp_apsides(tjd, SEI_INTP_APOG, iflag, serr);
    iflag = ndp->xflgs;
    if (retc == ERR) goto return_error;
```
then the shared tail `x[0..24] = xp[0..24]; return iflag`.

Points to note:
- Order: HELCTR/BARYCTR rejection first (returns `iflag`, zeros, **no error**), then range check.
- Range check uses the plain `tjd` against `[625000.5, 2818000.5]` (inclusive). Unlike `swi_moshmoon`
  (which has a 0.2 d tolerance), the +-0.1 d speed samples are NOT range-checked — `swi_intp_apsides`
  has no range check of its own.
- Unlike `SE_TRUE_NODE`, there is **no latitude zeroing** for these bodies.
- Error text: `"interpolated apsides not available at %s; restricted to %s - %s"` where `%s` is
  `jd_and_date`: `"JD %.1f = "` if `|tjd*10 - floor(tjd*10+0.5)| < 1e-6` else `"JD %.6f = "`;
  then `swe_revjul(tjd, gregflag, ...)` (`gregflag = SE_JUL_CAL` if `tjd < 2299160.5`) as
  `"%02d.%02d.%04d"`, `"j"` appended for Julian; if `hour != 0`, `swe_split_deg(hour,
  SE_SPLIT_DEG_ROUND_SEC, ...)` as `" %d:%02d:%02d TT"`. (sweph.c:2237-2258.)
- `plaus_iflag` (sweph.c:6340+, runs in `swe_calc` before `swecalc`) already: strips HELCTR|BARYCTR
  when TOPOCTR is set (so **TOPOCTR + HELCTR does NOT hit the rejection** — the request becomes
  plain topocentric, but TOPOCTR is then simply ignored by `intp_apsides`); sets NOABERR|NOGDEFL for
  HELCTR/BARYCTR; sets NONUT if J2000; sets NONUT if SIDEREAL; sets NOGDEFL|NOABERR if TRUEPOS;
  strips JPLHOR/JPLHOR_APPROX for `SE_INTP_APOG/PERG` (sweph.c:6400-6403 — silently, no warning:
  the earlier non-JPL warning at 6395 applies only when not on the JPL file).
- `MOSEPH` is NOT forced. `intp_apsides` stores `ndp->xflgs = iflag` unchanged, and `swecalc`
  returns `iflag = ndp->xflgs`, so the returned flags keep whatever ephemeris bit the caller had
  (default SWIEPH). The Rust `flags_used` should therefore echo the requested ephemeris bit, not
  MOSEPH, and no "using Moshier" warning is emitted. (Verify what the Rust osculating-node path does
  and match that convention.)
- The Rust `Body::IntpApogee`/`IntpPerigee` currently route to `file_data_planet` in
  `context.rs:3812` and are listed in `crossings.rs:284`, `orbit.rs:282`, `context.rs:418` (those
  are existing match arms, probably "not supported" stubs to revisit).
- The Moshier-backend ephemeris is needed for no file: works with no ephe files at all.

---

## Part B — `intp_apsides` (sweph.c:5879-6030)

```c
static int intp_apsides(double tjd, int ipl, int32 iflag, char *serr)
{
  double daya[2];
  double speed_intv = 0.1;
  double t, dt;
  double xpos[3][6], xx[6], x[6];
  oe = &swed.oec;  nut = &swed.nut;  ndp = &swed.nddat[ipl];
  /* cache check (flg1==flg2 && tjd==ndp->teval ...) -> return OK: DROP in stateless port */
```

### B.1 Three apsides

```c
  for (t = tjd - speed_intv, i = 0; i < 3; t += speed_intv, i++) {
    if (! (iflag & SEFLG_SPEED) && i != 1) continue;
    swi_intp_apsides(t, xpos[i], ipl);
  }
```
Epochs: `i=0` -> `tjd - 0.1`, `i=1` -> `tjd - 0.1 + 0.1`, `i=2` -> that `+ 0.1`. NOTE `t` is
accumulated by repeated addition, so `xpos[1]` is evaluated at `(tjd - 0.1) + 0.1`, which is NOT
bit-identical to `tjd`, and `xpos[2]` at `((tjd - 0.1) + 0.1) + 0.1`. Reproduce the accumulation
literally (`let mut t = tjd - 0.1; ... t += 0.1`). Without SPEED only `i=1` is computed (and used).
`ipl` here is the internal `SEI_INTP_APOG`/`SEI_INTP_PERG`. `xpos[i]` = `{lon (rad), lat (rad), dist (AU)}`
(3 doubles written; the other 3 slots of `xpos[i][6]` are uninitialised and unused).

### B.2 Position and speed (ecliptic polar of date, radians)

```c
  for (i = 0; i < 3; i++) {
    xx[i] = xpos[1][i];
    xx[i+3] = 0;
  }
  if (iflag & SEFLG_SPEED) {
    xx[3] = swe_difrad2n(xpos[2][0], xpos[0][0]) / speed_intv / 2.0;
    xx[4] = (xpos[2][1] - xpos[0][1]) / speed_intv / 2.0;
    xx[5] = (xpos[2][2] - xpos[0][2]) / speed_intv / 2.0;
  }
  memset((void *) ndp->xreturn, 0, 24 * sizeof(double));
  /* ecliptic polar to cartesian */
  swi_polcart_sp(xx, xx);
```
Speed is a plain central difference (NOT the quadratic 3-point formula used for the regular Moshier
Moon or the osc node), with longitude difference wrapped by `swe_difrad2n`. Evaluation order:
`(a - b) / speed_intv / 2.0`. Position `xx` is the **mean ecliptic of date, no nutation** polar vector;
`swi_polcart_sp` converts pos+speed polar -> cartesian (`polar_to_cartesian_with_speed`).

### B.3 Light-time (with a C quirk — port literally)

```c
  /* light-time */
  if (!(iflag & SEFLG_TRUEPOS)) {
    dt = sqrt(square_sum(xx)) * AUNIT / CLIGHT / 86400.0;
    for (i = 1; i < 3; i++)
      xx[i] -= dt * xx[i+3];
  }
```
**C quirk**: the loop starts at `i = 1`, so only `xx[1]` (y) and `xx[2]` (z) are corrected; `xx[0]` (x)
is NOT. (Almost certainly an upstream bug — should be `i = 0` — but golden parity requires
reproducing it.) Without SPEED `xx[3..5] = 0`, so the loop is a no-op. TRUEPOS skips it. No aberration,
no light deflection, no topocentric shift, no ICRS bias anywhere in this path.

```c
  for (i = 0; i <= 5; i++) ndp->xreturn[i+6] = xx[i];     /* ecliptic cartesian (mean ecl of date) */
  /* equatorial cartesian */
  swi_coortrf2(ndp->xreturn+6, ndp->xreturn+18, -oe->seps, oe->ceps);
  if (iflag & SEFLG_SPEED)
    swi_coortrf2(ndp->xreturn+9, ndp->xreturn+21, -oe->seps, oe->ceps);
  ndp->teval = tjd;  ndp->xflgs = iflag;  ndp->iephe = iflag & SEFLG_EPHMASK;
```
`oe = &swed.oec` is the **mean obliquity of date at `tjd`** (refreshed by `swi_check_ecliptic(tjd,...)`
in `swecalc` before dispatch) — use obliquity at `tjd`, NOT at the sample epochs.

### B.4 Output pipeline (branch on flags)

Three mutually exclusive branches. Compare with `lunar_osc_elem` D.4 (see "Reuse" below).

**1. SIDEREAL** (`iflag & SEFLG_SIDEREAL`; `plaus_iflag` has already added NONUT):
```c
    if ((swed.sidd.sid_mode & SE_SIDBIT_ECL_T0) || (swed.sidd.sid_mode & SE_SIDBIT_SSY_PLANE)) {
      for (i = 0; i <= 5; i++) x[i] = ndp->xreturn[18+i];      /* equatorial of date, un-nutated */
      swi_precess(x, tjd, iflag, J_TO_J2000);
      if (iflag & SEFLG_SPEED) swi_precess_speed(x, tjd, iflag, J_TO_J2000);
      if (swed.sidd.sid_mode & SE_SIDBIT_ECL_T0)
        swi_trop_ra2sid_lon(x, ndp->xreturn+6, ndp->xreturn+18, iflag);
      else if (swed.sidd.sid_mode & SE_SIDBIT_SSY_PLANE)
        swi_trop_ra2sid_lon_sosy(x, ndp->xreturn+6, iflag);
      swi_cartpol_sp(ndp->xreturn+6, ndp->xreturn);
      swi_cartpol_sp(ndp->xreturn+18, ndp->xreturn+12);
    } else {  /* traditional */
      swi_cartpol_sp(ndp->xreturn+6, ndp->xreturn);
      if (swi_get_ayanamsa_with_speed(ndp->teval, iflag, daya, serr) == ERR) return ERR;
      ndp->xreturn[0] -= daya[0] * DEGTORAD;
      ndp->xreturn[3] -= daya[1] * DEGTORAD;
      swi_polcart_sp(ndp->xreturn, ndp->xreturn+6);
      swi_cartpol_sp(ndp->xreturn+18, ndp->xreturn+12);
    }
```
(`ndp->teval == tjd` here.) This is the same three-way shape as the osc-node/`app_pos_rest` sidereal
branch. Difference from the osc path: the precess-to-J2000 input is the equatorial vector as built in
B.3 (no nutation was ever applied, so no `nutate(backward)` removal step is needed — with NONUT set
it is equivalent).

**2. J2000** (`else if (iflag & SEFLG_J2000)`; NONUT already set):
```c
    for (i = 0; i <= 5; i++) x[i] = ndp->xreturn[18+i];
    swi_precess(x, tjd, iflag, J_TO_J2000);
    if (iflag & SEFLG_SPEED) swi_precess_speed(x, tjd, iflag, J_TO_J2000);
    for (i = 0; i <= 5; i++) ndp->xreturn[18+i] = x[i];
    swi_cartpol_sp(ndp->xreturn+18, ndp->xreturn+12);
    swi_coortrf2(ndp->xreturn+18, ndp->xreturn+6, swed.oec2000.seps, swed.oec2000.ceps);
    if (iflag & SEFLG_SPEED)
      swi_coortrf2(ndp->xreturn+21, ndp->xreturn+9, swed.oec2000.seps, swed.oec2000.ceps);
    swi_cartpol_sp(ndp->xreturn+6, ndp->xreturn);
```
This is the same re-projection as the J2000 `elif` in `lunar_osc_elem` D.4 (`osc_output_frame`).

**3. Tropical, of date** (default):
```c
    /* precession has already been taken into account, but not nutation */
    if (!(iflag & SEFLG_NONUT))
      swi_nutate(ndp->xreturn+18, iflag, FALSE);              /* equatorial: mean -> true; with SPEED adds nutv rate term */
    swi_cartpol_sp(ndp->xreturn+18, ndp->xreturn+12);         /* equatorial polar */
    swi_coortrf2(ndp->xreturn+18, ndp->xreturn+6, oe->seps, oe->ceps);   /* -> ecliptic cartesian */
    if (iflag & SEFLG_SPEED)
      swi_coortrf2(ndp->xreturn+21, ndp->xreturn+9, oe->seps, oe->ceps);
    if (!(iflag & SEFLG_NONUT)) {
      swi_coortrf2(ndp->xreturn+6, ndp->xreturn+6, nut->snut, nut->cnut);
      if (iflag & SEFLG_SPEED)
        swi_coortrf2(ndp->xreturn+9, ndp->xreturn+9, nut->snut, nut->cnut);
    }
    swi_cartpol_sp(ndp->xreturn+6, ndp->xreturn);             /* ecliptic polar */
```
IMPORTANT difference from the osc node path: here nutation is applied FORWARD with the full matrix
(`swi_nutate(..., FALSE)`, including the `nutv` speed-correction term — `NUT_SPEED_INTV = 0.0001`)
on the equatorial vector and then the ecliptic is rebuilt via `oe` + `nut` (true ecliptic of date).
`lunar_osc_elem`'s samples already carry nutation via `plan_for_osc_elem`, so its D.4 only goes
*ecliptic -> equatorial -> remove-nutation-rotation*. Do NOT reuse `osc_output_frame` for the tropical
branch as-is; it does a different (inverse) nutation sequence. (`calc.rs::nutate(pos, eps, nut, nutv,
has_speed, backward)` with `backward=false` is the call needed.) Note `swi_coortrf2(a, a, ...)` in-place
rotation about the x axis: `swed.nut.snut/cnut` are `sin/cos(nutlo[1])` (nutation in obliquity).

### B.5 Final conversion (same as the osc-node tail)

```c
  for (i = 0; i < 2; i++) {
    ndp->xreturn[i]    *= RADTODEG;  ndp->xreturn[i+3]  *= RADTODEG;   /* ecliptic lon/lat + speeds */
    ndp->xreturn[i+12] *= RADTODEG;  ndp->xreturn[i+15] *= RADTODEG;   /* equatorial */
  }
  ndp->xreturn[0]  = swe_degnorm(ndp->xreturn[0]);
  ndp->xreturn[12] = swe_degnorm(ndp->xreturn[12]);
  return OK;
```
`xreturn` layout (24): `[0..5]` ecl polar (deg), `[6..11]` ecl cartesian, `[12..17]` equ polar (deg),
`[18..23]` equ cartesian — the standard layout consumed by `extract_output` / XYZ / EQUATORIAL / RADIANS
handling downstream (RADIANS is NOT handled here; the radians->degrees is unconditional — the
commented-out `if (!(iflag & SEFLG_RADIANS))` — C's `swe_calc` front end undoes it; same as osc node).
Distance `xreturn[2]` is in AU (geocentric Moon-apsis distance, i.e. the extremal Moshier lunar
distance incl. light-time effect on y,z only).

Flags honoured/stripped summary:

| Flag | Effect |
|---|---|
| HELCTR / BARYCTR (without TOPOCTR) | rejected in dispatch (zeros, return iflag) |
| TOPOCTR | geocentric result, but with SPEED (and no NOABERR) swe_calc takes its 3-call speed path (sweph.c:435, dt = PLAN_SPEED_INTV = 0.0001): the speed is a 3-point difference of full intp_apsides calls, and at the range start the t-dt call fails the range check. Also suppresses the HELCTR/BARYCTR rejection (plaus_iflag) |
| TRUEPOS | skips light-time (B.3); plaus_iflag also sets NOABERR/NOGDEFL (irrelevant here) |
| NOABERR / NOGDEFL | irrelevant — aberration/deflection never applied |
| J2000 | branch 2 (NONUT set by plaus_iflag) |
| SIDEREAL | branch 1 (NONUT set by plaus_iflag; J2000 ignored when SIDEREAL set since `if/else if`) |
| NONUT | skips nutation in branch 3 |
| SPEED | needs 3 samples; without it only `xpos[1]`, speeds zero |
| EPHMASK | unchanged in `xflgs`; Moshier always used |
| `ndp->xflgs` | = the `iflag` passed in (post-`plaus_iflag`), returned to the caller |

---

## Part C — `swi_intp_apsides` (swemmoon.c:1854-1913)

Signature: `int swi_intp_apsides(double J, double *pol, int ipli)`; writes `pol[0..3]` = `moonpol`
(lon rad, lat rad, dist AU) of the extremal-distance Moon. `ipli` is `SEI_INTP_PERG` or `SEI_INTP_APOG`.
Quoted literally (declarations trimmed):

```c
ii=1;
zMP=27.55454988;
fNF = 27.212220817/zMP;/**/
fD  = 29.530588835/zMP;/**/
fLP = 27.321582/zMP;/**/
fM  = 365.2596359/zMP;
fVe = 224.7008001/zMP;
fEa = 365.2563629/zMP;
fMa = 686.9798519/zMP;
fJu = 4332.589348/zMP;
fSa = 10759.22722/zMP;
T = (J-J2000)/36525.0;
T2 = T*T;
T4 = T2*T2;
mean_elements();
mean_elements_pl();
sNF = NF;
sD  = D;
sLP = SWELP;
sMP = MP;
sM  = M ;
sVe = Ve;
sEa = Ea;
sMa = Ma;
sJu = Ju;
sSa = Sa;
sNF = mods3600(NF);
sD  = mods3600(D);
sLP = mods3600(SWELP);
sMP = mods3600(MP);
if (ipli == SEI_INTP_PERG) {MP = 0.0; niter = 5;}
if (ipli == SEI_INTP_APOG) {MP = 648000.0; niter = 4;}
cMP = 0;
dd = 18000.0;
for (iii= 0; iii<=niter; iii++) {/**/
 dMP = sMP - MP;
 mLP = sLP - dMP;
 mNF = sNF - dMP;
 mD  = sD  - dMP;
 mMP = sMP - dMP;
 for (ii = 0; ii <=2; ii++) {/**/
   MP = mMP + (ii-1)*dd;       /**/
   NF = mNF + (ii-1)*dd/fNF;
   D  = mD  + (ii-1)*dd/fD;
   SWELP = mLP + (ii-1)*dd/fLP;
   M  = sM  + (ii-1)*dd/fM ;
   Ve = sVe + (ii-1)*dd/fVe;
   Ea = sEa + (ii-1)*dd/fEa;
   Ma = sMa + (ii-1)*dd/fMa;
   Ju = sJu + (ii-1)*dd/fJu;
   Sa = sSa + (ii-1)*dd/fSa;
   moon1();
   moon2();
   moon3();
   moon4();
   if (ii==1) {
     for( i=0; i<3; i++ ) pol[i] = moonpol[i];
   }
   rsv[ii] = moonpol[2];
 }
 cMP = (1.5*rsv[0] - 2*rsv[1] + 0.5*rsv[2]) / (rsv[0] + rsv[2] - 2*rsv[1]);/**/
 cMP *= dd;
 cMP = cMP - dd;
 mMP += cMP;
 MP = mMP;
 dd /= 10;
}
return(0);
```

### Algorithm walkthrough

1. Compute the Moshier mean arguments at `J` (`mean_elements` -> `M, NF, MP, D, SWELP`;
   `mean_elements_pl` -> `Ve, Ea, Ma, Ju, Sa`; all in arcsec). Save as `sX` ("start"). The lunar ones
   `sNF, sD, sLP(=SWELP), sMP` are re-wrapped with `mods3600` (the earlier plain copies are dead
   assignments, immediately overwritten — `mean_elements` already adds secular terms after its
   own `mods3600`, so re-wrapping changes values slightly: keep it). `sM, sVe, sEa, sMa, sJu, sSa`
   are NOT re-wrapped.
2. Target mean anomaly `MP_target`: 0 (perigee) or 648000" (apogee). `niter` = 5 resp. 4.
3. Outer loop `iii = 0..=niter` (6 resp. 5 passes), step `dd` starting at 18000" and divided by 10 each pass:
   - `dMP = sMP - MP` — at `iii = 0`, `MP` is the target set in step 2; at later passes `MP` was set to
     `mMP` at the end of the previous pass (`MP = mMP`). So `dMP` = how far the *start* anomaly lies
     from the current best guess.
   - `mLP, mNF, mD, mMP = s* - dMP`: shift lunar longitude, node argument, elongation and anomaly all by the
     same amount `dMP` ("move Moon along its orbit so MP = guess; the mean-motion partners move rigidly").
     **Planetary arguments (`M, Ve, Ea, Ma, Ju, Sa`) are NOT shifted by `dMP`**, only offset by `(ii-1)*dd/f*`.
   - Inner loop `ii = 0,1,2`, offset `(ii-1)*dd` in {-dd, 0, +dd}: set
     `MP = mMP + (ii-1)*dd`, `NF = mNF + (ii-1)*dd/fNF`, `D = mD + (ii-1)*dd/fD`,
     `SWELP = mLP + (ii-1)*dd/fLP`, `M = sM + (ii-1)*dd/fM`, `Ve/Ea/Ma/Ju/Sa` likewise; then run the full
     `moon1(); moon2(); moon3(); moon4();` and record `rsv[ii] = moonpol[2]` (distance, AU, after
     `moon4`'s `/(AUNIT/1000)`). At `ii == 1` copy `moonpol[0..3]` into `pol`.
   - Parabola vertex: `cMP = (1.5*rsv[0] - 2*rsv[1] + 0.5*rsv[2]) / (rsv[0] + rsv[2] - 2*rsv[1])` is the
     vertex position in units of `dd` measured from `ii=0` (range [0,2] for a bracketed extremum);
     `cMP *= dd; cMP = cMP - dd;` converts to an offset from the centre sample; `mMP += cMP`; `MP = mMP`;
     `dd /= 10`.
   - Note `(ii-1)` is an `int`: `(ii-1)*dd` is `int * double` (exact); `(ii-1)*dd/fNF` evaluates left to right
     as `((ii-1)*dd)/fNF`. Keep this order.
4. **`pol` is from the `ii == 1` sample of the LAST outer pass**, taken at `MP = mMP` as it was at the
   *start* of that pass — i.e. before that pass's own `cMP` correction. The final correction is
   computed and discarded (it only updates `mMP`/`MP`, which are not read again). Replicate this; do not
   "improve" by re-evaluating at the refined `mMP`.
5. The distance in `pol[2]` is the Moshier geocentric distance in AU at that sample; the longitude/latitude
   are ecliptic-of-date radians (`moon4`: `moonpol[0] = STR * mods3600(moonpol[0])`, `moonpol[1] = STR * moonpol[1]`).
   The returned `int` is always 0. No error paths.

### Floating-point fidelity cautions

- `cMP` division can be `0/0` or blow up if the three distances are collinear; C has no guard. Port as-is
  (no clamping).
- All `f*` ratios are computed once at the top as quotients with `zMP`.
- `iii` pass count: PERG `5` => 6 passes, so final `dd = 18000/10^5` before the loop exits (value unused).
- The `moon1..moon4` calls here use the *modified* `MP/NF/D/SWELP/M/Ve/...` and the *unmodified* `T`, `T2`
  (computed once from `J`). `moon1()` etc. read `T` (a global); `moon3` reads `T` too for
  `l += (((l4*T + l3)*T + l2)*T + l1)*T*1.0e-5`. The `T3` global is not set by `swi_intp_apsides`
  and not read by the moon1-4 path (T3/T4 only used by `swi_mean_node`/`swi_mean_apog`, swemmoon.c:1502/1527/1575).

---

## Part D — Shared helpers vs. intp-specific; global state

### D.1 Shared with the regular Moshier Moon (`swi_moshmoon2`, swemmoon.c:848-862)

`swi_moshmoon2(J)` does exactly: `T=(J-J2000)/36525; T2=T*T; mean_elements(); mean_elements_pl(); moon1(); moon2(); moon3(); moon4();
pol = moonpol`. `swi_intp_apsides` is the same sequence but with the mean-argument globals **overwritten
between `mean_elements*()` and `moon1()`**. So everything downstream of the mean arguments (`moon1`-`moon4`,
`chewm`, `sscc`, tables, `z[]`) is shared and unchanged. Intp-specific logic is only the argument shifting +
parabola search (Part C) and `intp_apsides` (Part B).

### D.2 Global/static state in swemmoon.c (hazard inventory)

All `static TLS`: `ss[5][8]`, `cc[5][8]`, `l`, `B`, `moonpol[3]`, `SWELP`, `M`, `MP`, `D`, `NF`, `T`, `T2`,
`T3`, `T4`, `f`, `g`, `Ve`, `Ea`, `Ma`, `Ju`, `Sa`, `cg`, `sg`, `l1..l4`. Specifics:

| Global | Role in intp apsides | Stateless-port hazard |
|---|---|---|
| `T`, `T2` | set at top of `swi_intp_apsides` from `J`, read by `mean_elements*()`, `moon1`, `moon3` | Pure function of `J`; no leak. (`T4 = T2*T2` is set but unused.) |
| `M, NF, MP, D, SWELP, Ve, Ea, Ma, Ju, Sa` | the search overwrites these directly each inner step | In Rust pass them as explicit inputs (`MeanElements` + `PlanetaryElements`) per evaluation; do NOT mutate shared state. NOTE `M` (solar anomaly) is also shifted (`sM + (ii-1)*dd/fM`); it is a field of `MeanElements`. |
| `ss`, `cc` | zeroed at the start of `moon1` (the 2009 Pinnamaneni fix, swemmoon.c:1193-1204) then filled by `sscc` | Safe: fully reset each `moon1()`. Rust `MoonState` already owns them per call. |
| `l`, `l1..l4`, `B`, `f`, `g`, `cg`, `sg` | each assigned (`=`, not `+=`) at the start of the T^0/T^1.. blocks in `moon1`/`moon2` before first `+=` | Safe; no value carried between calls in this path. (`l1`'s first statement `l1 = 23123.70*cg - 10570.02*sg` assigns; `l3`, `l4` likewise assigned in moon1 before `+=`.) |
| `moonpol[3]` | scratch; zeroed at moon1 start | Safe |
| `swed.oec`, `swed.nut`, `swed.nutv`, `swed.oec2000` | read in `intp_apsides` B.3-B.4 | Replace by explicit `obliquity(tjd)`, `nutation(tjd)`, `nutation(tjd - NUT_SPEED_INTV)` (as `nutv`), `obliquity(J2000)`. NB these are at `tjd`, not at the sample epochs. |
| `swed.nddat[SEI_INTP_*]` cache + `ndp->teval/xflgs` | cache short-circuit at the top of `intp_apsides` | Drop (no numerical effect). |
| `swed.sidd` | sidereal mode bits | existing sidereal plumbing |
| (compare osc node) `swed.pldat[SEI_MOON].teval=0`, `xear`, `xsun` | **not used** here | Intp apsides touches no Sun/Earth/Moon save areas: purely analytic. |

One subtle global-state quirk to be aware of (does NOT affect `swi_intp_apsides` itself): `mean_elements()` reads the global `T2`
(see `mean_elements_t2` doc in Rust — `swi_mean_lunar_elements` leaves `T2` stale). In `swi_intp_apsides`, `T` and
`T2` are set consistently before `mean_elements()`, so call `mean_elements(t)` (with `t2 = t*t`) — no stale-`T2` hack needed.

### D.3 Rust helpers (src/moshier/moon.rs) that correspond

(Found via `sutra_explore`; Rust line numbers from the current tree.)

| C | Rust | Notes |
|---|---|---|
| `mean_elements()` | `pub fn mean_elements(t: f64) -> MeanElements` (moon.rs:65) | returns `{m, nf, mp, d, swelp}` in arcsec, no globals |
| `mean_elements_pl()` | `fn mean_elements_pl(t, t2) -> PlanetaryElements` (moon.rs:116) | `{ve, ea, ma, ju, sa}`; struct + fn are PRIVATE — widen to `pub(super)`/`pub(crate)` |
| `moon1(); moon2(); moon3(); moon4();` | `fn moon1(&mut MoonState, &MeanElements)` (244), `moon2` (485), `moon3` (598), `moon4(&mut MoonState)` (610) | all private; `MoonState` (moon.rs:45) holds `t, ve, ea, ma, ju, sa, l, l1..l4, b, f_arg, moonpol, ss, cc` |
| `swi_moshmoon2` | `pub fn moshmoon2(jd) -> [f64; 3]` (moon.rs:618) | **blueprint** for the new `intp_apsides_polar(jd, which)`: same `MoonState { t, ve.. }` construction. The intp version must build a fresh `MeanElements` (`m, nf, mp, d, swelp`) AND fresh `ve/ea/ma/ju/sa` in the `MoonState` for each inner sample (all ten shifted, as above) and then call `moon1..moon4`. Best refactor: extract the `MoonState` construction + `moon1..4` into a helper `moon_polar(t, &MeanElements, &PlanetaryElements) -> [f64;3]` used by both `moshmoon2` and the new function (avoids duplicating the sequence). |
| `mods3600` | `crate::math::mods3600` (math.rs:53) | |
| `swe_difrad2n` | `crate::math::diff_radians` (math.rs:73) | verify it is the `[-PI, PI)` wrap of `p1 - p2` (`radnorm` then `>= PI -> - 2PI`) |
| `swi_polcart_sp` | `crate::math::polar_to_cartesian_with_speed([f64;6])` (math.rs:299) | |
| `swi_cartpol_sp` | `cartesian_to_polar_with_speed` | |
| `swi_coortrf2` | `rotate_x_sincos` | |
| `swi_nutate(..., FALSE)` | `calc::nutate(pos, eps, nut, nutv, has_speed, backward=false)` (calc.rs:331) | note the file's comment on matrix orientation |
| `swi_precess` / `swi_precess_speed` | existing precession fns used by `osc_output_frame` | |

The new Rust function should live in `src/moshier/moon.rs` (module tree mirrors `swemmoon.c`), exposed
as `pub fn intp_apsides_polar(jd: f64, apogee: bool) -> [f64; 3]`; the `intp_apsides` (B) logic belongs in
`src/calc.rs` next to `lunar_osc_elem` (it goes through `calc.rs` like other application-level bodies).

---

## Part E — What is reused from the osculating-apogee pipeline (`docs/c-ref-nodaps.md` Part D)

Same:
- Geocentric only; HELCTR/BARYCTR rejected in dispatch (returns zeros + `iflag`, no error). Same dispatch
  shape (D.5), same `xreturn[24]` layout, same final degrees + `swe_degnorm(xreturn[0], [12])` tail (D.4's last block).
- Same three-way post-processing split: SIDEREAL (ECL_T0 / SSY_PLANE rigorous, else traditional
  ayanamsa subtraction with speed) / J2000 re-projection / tropical. The Rust `calc_inner -> apply_sidereal`
  plumbing (`context.rs:2839`, takes `xreturn`, `x2000`, ...) and the J2000 re-projection block of
  `osc_output_frame` (`calc.rs:1196`) can be reused for branches 1 and 2. The sidereal `x2000` for
  ECL_T0/SSY_PLANE is "equatorial-of-date precessed to J2000" (no nutation removal needed here since NONUT is set).
- No light-time/aberration/deflection/bias *machinery*: light time here is the lone `dt*speed` y,z hack (B.3).
- Stateless: drop the `nddat` cache.

Different (do NOT copy the osc pipeline blindly):
- No `swi_plan_for_osc_elem` and no osculating-ellipse math (no `Gmsm`, no `xnorm`, no node).
- Samples are **ecliptic-polar-of-date** values from the Moshier series, not equatorial J2000 cartesian
  from a backend, and they are NOT rotated by precession/nutation before the speed difference: the
  speed is differenced in the *mean ecliptic of date* polar frame (`swe_difrad2n` on longitude).
- Sample order and epochs: `[tjd-0.1, (tjd-0.1)+0.1, ...+0.1]` (i=0,1,2; centre = index 1) vs. osc's
  `[tjd-intv, tjd+intv, tjd]` (centre = index 2).
- Speed: plain central difference on polar components (lon wrapped) — osc also uses a plain central
  difference but on cartesian components after rotation.
- Tropical branch applies nutation FORWARD to the equatorial vector (`swi_nutate(..., FALSE)` with the
  `nutv` rate term) and rebuilds ecliptic through true-obliquity (`oe` then `nut`); osc's D.4 instead runs
  ecliptic -> equatorial -> *un*-nutate (`-nut.snut`) because its inputs were already nutated. So
  `osc_output_frame` is only partly reusable (its J2000/sidereal tails yes, its tropical head no).
- Light-time: osc Moshier branch has NONE (sweph.c:5336-5354); intp has the buggy y,z-only `dt*speed`
  correction (unless TRUEPOS).
- No `speed_intv` backend selection; fixed `0.1`.
- Range: osc Moshier moon allows `MOSHLUEPH_START-0.2 .. MOSHLUEPH_END+0.2`; intp checks the exact
  `[625000.5, 2818000.5]` at `tjd` and returns an error (osc has no such explicit error in dispatch; it falls to
  `swi_moshmoon`'s range error).
- No latitude zeroing for the interpolated points.
- Both APOG and PERG are computed independently (one call each; `ipl` selects the target `MP`) — no
  paired compute-both structure as with `lunar_osc_elem`.

---

## Porting checklist

1. Make `PlanetaryElements`, `mean_elements_pl`, `MoonState`, `moon1..moon4` reachable (`pub(super)`) or add the
   helper `moon_polar(...)` and `intp_apsides_polar` in `moon.rs`.
2. Implement `intp_apsides_polar(jd, apogee)` exactly per Part C (including `(tjd-0.1)+0.1` accumulation in the
   caller, the `mods3600` re-wrap of `sNF/sD/sLP/sMP` only, last-pass-pre-correction `pol`).
3. Implement `intp_apsides` (Part B) in `calc.rs`, with the y,z-only light-time loop, central difference speed with
   `diff_radians`, and the three output branches.
4. Wire in `Ephemeris::calc`: HELCTR/BARYCTR -> zeros + flags (no error); range error message; echo requested
   ephemeris bit in returned flags; no Sun/Earth needed.
5. Golden tests: positions 1e-9 (pure Moshier math, should be bit-near); speeds same tolerance
   (all deterministic, no global-cache artifacts — unlike osc node, there is no stateless boundary here, since the
   C path reads only `swed.oec`/`swed.nut` at `tjd`, which Rust recomputes identically). Cover APOG and PERG,
   SPEED on/off, TRUEPOS, NONUT, J2000, SIDEREAL (traditional + ECL_T0 + SSY_PLANE), out-of-range JD error text,
   HELCTR/BARYCTR zero return, and edge JDs near `625000.5` / `2818000.5`.
