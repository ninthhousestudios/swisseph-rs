# C Reference: Delta-T — swephlib.c

Porting reference for the ΔT (ET − UT) computation. Read this instead of the C source.

## Function Map

> Line numbers in this table and the sections above "v2.10.04 changes" refer to the OLDER C (v2.10.3bfinal) unless marked. The v2.10.04 line numbers for every function are listed at the top of the "v2.10.04 changes" section at the end of this doc, and that section supersedes older text where they conflict (default model, adjust_for_tidacc, dt[] table, TABEND).

| C function | Location | Port? |
|---|---|---|
| `swe_deltat_ex` | swephlib.c:2701–2709 | Thin public wrapper |
| `swe_deltat` | swephlib.c:2712–2716 | Legacy wrapper (guesses ephe flag) |
| `calc_deltat` | swephlib.c:2545–2699 | Main dispatcher — yes |
| `deltat_aa` | swephlib.c:2733–2839 | 1620–present table + future — yes |
| `deltat_longterm_morrison_stephenson` | swephlib.c:2841–2846 | Long-term parabola — yes |
| `deltat_stephenson_morrison_1997_1600` | swephlib.c:2848–2887 | Historical model 1997 — yes |
| `deltat_stephenson_morrison_2004_1600` | swephlib.c:2890–2933 | Historical model 2004 — yes |
| `deltat_stephenson_etc_2016` | swephlib.c:3001–3036 | Historical model 2016 — yes |
| `deltat_stephenson_etc_2020` | swephlib.c:3044–3093 (v2.10.04) | NEW in v2.10.04: default model before 1962 — yes. See "v2.10.04 changes" |
| `deltat_espenak_meeus_1620` | swephlib.c:3038–3084 | Historical model EM2006 — yes |
| `adjust_for_tidacc` | swephlib.c:3143–3151 | Tidal correction — yes |
| `bessel` | swephlib.c:2004–2067 | Used by nutation EOP only — skip |
| `init_dt` | swephlib.c:3249–3293 (oracle 255717a) | Reads swe_deltat.txt / sedeltat.txt — yes, see "External delta-T file (init_dt)" |
| `swe_set_delta_t_userdef` | swephlib.c:3176–3183 | User override — skip |
| `swe_set_tid_acc` | swephlib.c:3165–3174 | Manual tidal acc — skip |
| `swe_get_tid_acc` | swephlib.c:3154–3157 | Getter — skip |
| `swi_get_tid_acc` | swephlib.c:3198–3240 | Internal tid_acc lookup — yes |
| `swi_set_tid_acc` | swephlib.c:3242–3261 | Internal tid_acc set — yes |

Output unit: **days** (all functions divide by 86400.0 at the end).

## Year Conversion Formulas

Three distinct Y formulas appear — use the right one for each context:

```
J2000 = 2451545.0   // TT noon, 2000 Jan 1 (sweph.h:67)

// Julian year, used in calc_deltat routing and some models
Y     = 2000.0 + (tjd - 2451545.0) / 365.25

// Gregorian year, used in most model functions (Gregorian leap-year spacing)
Ygreg = 2000.0 + (tjd - 2451545.0) / 365.2425

// Table year, used in deltat_aa for table indexing (note: 2451544.5, not J2000!)
Ytab  = 2000.0 + (tjd - 2451544.5) / 365.25
     = Y + 0.5/365.25  ≈ Y + 0.001369
```

The 0.5-day offset in `Ytab` vs `Y` means that table lookups land on Jan 1 midnight rather
than noon. This is a deliberate choice and does NOT affect results in practice beyond the
Bessel interpolation stencil position.

## Main Dispatcher (calc_deltat)

```
calc_deltat(tjd, iflag, *deltat, *serr):
    model = astro_models[SE_MODEL_DELTAT]
    if model == 0: model = SEMOD_DELTAT_DEFAULT  // = 5 = Stephenson2016

    // determine tid_acc from iflag / ephemeris file denum
    tid_acc = swi_get_tid_acc(...)   // see Tidal Acceleration section

    Y     = 2000.0 + (tjd - 2451545.0) / 365.25
    Ygreg = 2000.0 + (tjd - 2451545.0) / 365.2425

    // --- Model routing ---

    // DEFAULT: Stephenson/Morrison/Hohenkerk 2016
    if model == STEPHENSON_ETC_2016 && tjd < 2435108.5:  // before ~1 Jan 1955
        *deltat = deltat_stephenson_etc_2016(tjd, tid_acc)
        // blend 1000-day linear transition into tabulated region
        if tjd >= 2434108.5:   // within 1000 days before 2435108.5
            *deltat += (1.0 - (2435108.5 - tjd) / 1000.0) * 0.6610218 / 86400.0
        return

    // Espenak & Meeus 2006 (used in SE 1.77–2.05.01)
    if model == ESPENAK_MEEUS_2006 && tjd < 2317746.13090277789:  // before ~1633.74
        *deltat = deltat_espenak_meeus_1620(tjd, tid_acc)
        return

    // Stephenson & Morrison 2004 (used in SE 1.72–1.76)
    if model == STEPHENSON_MORRISON_2004 && Y < 1620:
        if Y < 1600:
            *deltat = deltat_stephenson_morrison_2004_1600(tjd, tid_acc)
        else:  // 1600 <= Y < 1620: linear blend from dt2 end to dt start
            B  = 20.0  // TABSTART - TAB2_END
            iy = 26    // (1600 - (-1000)) / 100
            dd = (Y - 1600.0) / B
            ans = dt2[26] + dd * (dt[0] - dt2[26])  // dt2[26]=120, dt[0]=124.0
            ans = adjust_for_tidacc(ans, Ygreg, tid_acc, SE_TIDAL_26, false)
            *deltat = ans / 86400.0
        return

    // Stephenson 1997 (used in SE 1.64–1.71)
    if model == STEPHENSON_1997 && Y < 1620:
        if Y < 1600:
            *deltat = deltat_stephenson_morrison_1997_1600(tjd, tid_acc)
        else:  // 1600 <= Y < 1620: linear blend from dt97 end to dt start
            B  = 20.0  // TABSTART - TAB97_END
            iy = 42    // (1600 - (-500)) / 50
            dd = (Y - 1600.0) / B
            ans = dt97[42] + dd * (dt[0] - dt97[42])  // dt97[42]=110, dt[0]=124.0
            ans = adjust_for_tidacc(ans, Ygreg, tid_acc, SE_TIDAL_26, false)
            *deltat = ans / 86400.0
        return

    // Stephenson & Morrison 1984 (used before SE 1.64)
    if model == STEPHENSON_MORRISON_1984 && Y < 1620:
        if Y >= 948.0:
            B = 0.01 * (Y - 2000.0)
            ans = (23.58 * B + 100.3) * B + 101.6   // seconds
        else:  // before 948 AD
            B = 0.01 * (Y - 2000.0) + 3.75  // = 0.01*(Y - 1625)
            ans = 35.0 * B * B + 40.0        // seconds
        *deltat = ans / 86400.0
        return

    // 1620–present: tabulated AA data + future extrapolation
    if Y >= 1620:
        *deltat = deltat_aa(tjd, tid_acc)
        return

    // (unreachable dead-fall for unknown/legacy model with Y < 1620)
    *deltat = 0.0 / 86400.0
```

**Key JD boundary values:**

| JD | Meaning |
|---|---|
| 2435108.5 | 1 Jan 1955 (switch from 2016 model to IERS table) |
| 2434108.5 | 1000 days before, = ~6 Apr 1952 (start of 2016→table blend) |
| 2317746.130902... | ~1633.74 Gregorian (Espenak-Meeus boundary) |

## Tabulated Delta-T: dt[] Array

`static TLS double dt[TABSIZ_SPACE]` — swephlib.c:2431

- **TABSTART = 1620** (first year)
- **TABEND = 2028** (last hard-coded year)
- **TABSIZ = 2028 − 1620 + 1 = 409** entries
- **TABSIZ_SPACE = 509** (room for 100 extra entries from `swe_deltat.txt` file)
- Units: **seconds** (divide by 86400.0 for days)
- Spacing: **one entry per year** (Jan 1 of each year)

Full table (swephlib.c:2432–2495):

```
/* 1620–1659 */
124.00, 119.00, 115.00, 110.00, 106.00, 102.00, 98.00, 95.00, 91.00, 88.00,
 85.00,  82.00,  79.00,  77.00,  74.00,  72.00, 70.00, 67.00, 65.00, 63.00,
 62.00,  60.00,  58.00,  57.00,  55.00,  54.00, 53.00, 51.00, 50.00, 49.00,
 48.00,  47.00,  46.00,  45.00,  44.00,  43.00, 42.00, 41.00, 40.00, 38.00,
/* 1660–1699 */
 37.00,  36.00,  35.00,  34.00,  33.00,  32.00, 31.00, 30.00, 28.00, 27.00,
 26.00,  25.00,  24.00,  23.00,  22.00,  21.00, 20.00, 19.00, 18.00, 17.00,
 16.00,  15.00,  14.00,  14.00,  13.00,  12.00, 12.00, 11.00, 11.00, 10.00,
 10.00,  10.00,   9.00,   9.00,   9.00,   9.00,  9.00,  9.00,  9.00,  9.00,
/* 1700–1739 */
  9.00,   9.00,   9.00,   9.00,   9.00,   9.00,  9.00,  9.00, 10.00, 10.00,
 10.00,  10.00,  10.00,  10.00,  10.00,  10.00, 10.00, 11.00, 11.00, 11.00,
 11.00,  11.00,  11.00,  11.00,  11.00,  11.00, 11.00, 11.00, 11.00, 11.00,
 11.00,  11.00,  11.00,  11.00,  12.00,  12.00, 12.00, 12.00, 12.00, 12.00,
/* 1740–1779 */
 12.00,  12.00,  12.00,  12.00,  13.00,  13.00, 13.00, 13.00, 13.00, 13.00,
 13.00,  14.00,  14.00,  14.00,  14.00,  14.00, 14.00, 14.00, 15.00, 15.00,
 15.00,  15.00,  15.00,  15.00,  15.00,  16.00, 16.00, 16.00, 16.00, 16.00,
 16.00,  16.00,  16.00,  16.00,  16.00,  17.00, 17.00, 17.00, 17.00, 17.00,
/* 1780–1799 */
 17.00,  17.00,  17.00,  17.00,  17.00,  17.00, 17.00, 17.00, 17.00, 17.00,
 17.00,  17.00,  16.00,  16.00,  16.00,  16.00, 15.00, 15.00, 14.00, 14.00,
/* 1800–1819 */
 13.70,  13.40,  13.10,  12.90,  12.70,  12.60, 12.50, 12.50, 12.50, 12.50,
 12.50,  12.50,  12.50,  12.50,  12.50,  12.50, 12.50, 12.40, 12.30, 12.20,
/* 1820–1859 */
 12.00,  11.70,  11.40,  11.10,  10.60,  10.20,  9.60,  9.10,  8.60,  8.00,
  7.50,   7.00,   6.60,   6.30,   6.00,   5.80,  5.70,  5.60,  5.60,  5.60,
  5.70,   5.80,   5.90,   6.10,   6.20,   6.30,  6.50,  6.60,  6.80,  6.90,
  7.10,   7.20,   7.30,   7.40,   7.50,   7.60,  7.70,  7.70,  7.80,  7.80,
/* 1860–1899 */
  7.88,   7.82,   7.54,   6.97,   6.40,   6.02,  5.41,  4.10,  2.92,  1.82,
  1.61,    .10,  -1.02,  -1.28,  -2.69,  -3.24, -3.64, -4.54, -4.71, -5.11,
 -5.40,  -5.42,  -5.20,  -5.46,  -5.46,  -5.79, -5.63, -5.64, -5.80, -5.66,
 -5.87,  -6.01,  -6.19,  -6.64,  -6.44,  -6.47, -6.09, -5.76, -4.66, -3.74,
/* 1900–1939 */
 -2.72,  -1.54,   -.02,   1.24,   2.64,   3.86,  5.37,  6.14,  7.75,  9.13,
 10.46,  11.53,  13.36,  14.65,  16.01,  17.20, 18.24, 19.06, 20.25, 20.95,
 21.16,  22.25,  22.41,  23.03,  23.49,  23.62, 23.86, 24.49, 24.34, 24.08,
 24.02,  24.00,  23.87,  23.95,  23.86,  23.93, 23.73, 23.92, 23.96, 24.02,
/* 1940–1949 */
 24.33,  24.83,  25.30,  25.70,  26.24,  26.77, 27.28, 27.78, 28.25, 28.71,
/* 1950–1959 */
 29.15,  29.57,  29.97,  30.36,  30.72,  31.07, 31.35, 31.68, 32.18, 32.68,
/* 1960–1969 */
 33.15,  33.59,  34.00,  34.47,  35.03,  35.73, 36.54, 37.43, 38.29, 39.20,
/* 1970–1979 */
 40.18,  41.17,  42.23,  43.37, 44.4841, 45.4761, 46.4567, 47.5214, 48.5344, 49.5862,
/* 1980–1989 */
 50.5387, 51.3808, 52.1668, 52.9565, 53.7882, 54.3427, 54.8713, 55.3222, 55.8197, 56.3000,
/* 1990–1999 */
 56.8553, 57.5653, 58.3092, 59.1218, 59.9845, 60.7854, 61.6287, 62.2951, 62.9659, 63.4673,
/* 2000–2009 */
 63.8285, 64.0908, 64.2998, 64.4734, 64.5736, 64.6876, 64.8452, 65.1464, 65.4574, 65.7768,
/* 2010–2019 */
 66.0699, 66.3246, 66.6030, 66.9069, 67.2810, 67.6439, 68.1024, 68.5927, 68.9676, 69.2202,
/* 2020–2023 */
 69.3612, 69.3593, 69.2945, 69.1833,
/* Extrapolated: 2024–2028 */
 69.10,   69.00,   68.90,   68.80,   68.80,
```

Total hard-coded entries: 409 (1620.0 through 2028.0 inclusive, one per integer year).

## deltat_aa: Tabulated Interpolation + Future Extrapolation

swephlib.c:2733–2839

Handles dates from 1620 to future.

### Year Used for Table Lookup

```
Ytab = 2000.0 + (tjd - 2451544.5) / 365.25   // NOTE: 2451544.5 (midnight), not J2000 (noon)
```

### Bessel 4th-Order Interpolation (1620 to tabend)

Called when `Ytab <= tabend` (last non-zero entry in dt[]).

```
tabsiz = init_dt()         // normally 409 (TABSIZ), may be larger if swe_deltat.txt loaded
tabend = TABSTART + tabsiz - 1   // = 2028 normally

p_int = floor(Ytab)
iy    = (int)(p_int - TABSTART)  // 0-based index into dt[]
p     = Ytab - p_int             // fractional part, 0..1

// Clamp: iy must be in [0, tabsiz-1]
// The caller guarantees Ytab <= tabend, so iy < tabsiz.
// iy can equal tabsiz-1 if Ytab == tabend exactly.

// Zeroth order
ans = dt[iy]

// First order
k = iy + 1
if k >= tabsiz: goto done    // no next entry, return dt[iy]
ans += p * (dt[k] - dt[iy])

// Guard: need iy-1 >= 0 AND iy+2 < tabsiz for second differences
if iy - 1 < 0 || iy + 2 >= tabsiz: goto done

// First differences: d[i] = dt[k+1] - dt[k] for k = iy-2..iy+2
// Out-of-range entries are zeroed (boundary padding)
k = iy - 2
for i = 0..4:
    if k < 0 || k+1 >= tabsiz: d[i] = 0
    else: d[i] = dt[k+1] - dt[k]
    k += 1

// Second differences: 4 values
for i = 0..3: d[i] = d[i+1] - d[i]

B = 0.25 * p * (p - 1.0)
ans += B * (d[1] + d[2])

// Guard for third differences
if iy + 2 >= tabsiz: goto done

// Third differences: 3 values
for i = 0..2: d[i] = d[i+1] - d[i]
B = (2.0 / 3.0) * B              // = (1/6) * p * (p-1)
ans += (p - 0.5) * B * d[1]

// Guard for fourth differences
if iy - 2 < 0 || iy + 3 > tabsiz: goto done

// Fourth differences: 2 values
for i = 0..1: d[i] = d[i+1] - d[i]
B = 0.125 * B * (p + 1.0) * (p - 2.0)
ans += B * (d[0] + d[1])

done:
ans = adjust_for_tidacc(ans, Ytab, tid_acc, SE_TIDAL_26, false)
return ans / 86400.0
```

**CRITICAL boundary conditions:**

| iy value | Order achieved | Reason |
|---|---|---|
| 0 (year 1620) | 1st order only | iy-1 < 0 fails the second-diff guard |
| 1 (year 1621) | 2nd order only | iy-2 < 0 fails the fourth-diff guard |
| 2 (year 1622) | 3rd order | iy-2 == 0 passes third-diff guard; fourth-diff also fails: iy+3 = 5 which is <= tabsiz |
| 2 ≤ iy ≤ tabsiz-4 | 4th order | all guards pass |
| tabsiz-3 | 3rd order | iy+2 == tabsiz-1, iy+3 = tabsiz-2 ≤ tabsiz fails fourth-diff condition |
| tabsiz-2 | 2nd order | iy+2 >= tabsiz fails third-diff guard |
| tabsiz-1 | 1st order | iy+2 >= tabsiz immediately |

Note: the out-of-range zero-padding in the first-differences loop means that even when 2nd
differences are computed, stencil entries that fall before index 0 or at/beyond tabsiz are
treated as zero slope. This is NOT a full symmetric pad — it's asymmetric clamping to zero.

### Future Extrapolation (Ytab > tabend)

Two formula branches based on active model:

**Branch A — Stephenson 2016 model:**
```
B = (Ytab - 2000)
if Ytab < 2500:
    ans = B³ * 121.0/30000000.0 + B² / 1250.0 + B * 521.0/3000.0 + 64.0
    B2  = (tabend - 2000)
    ans2 = B2³ * 121.0/30000000.0 + B2² / 1250.0 + B2 * 521.0/3000.0 + 64.0
else:  // Y >= 2500
    B = 0.01 * (Ytab - 2000)
    ans = B² * 32.5 + 42.5
```

**Branch B — all other models:**
```
B  = 0.01 * (Ytab - 1820)
ans = -20 + 31 * B²
B2 = 0.01 * (tabend - 1820)
ans2 = -20 + 31 * B2²
```

**Slow 100-year transition into tabulated region (both branches, Y < 2500 only):**
```
if Ytab <= tabend + 100:
    ans3 = dt[tabsiz - 1]       // last table entry
    dd   = ans2 - ans3           // gap between formula(tabend) and last table value
    ans  += dd * (Ytab - (tabend + 100)) * 0.01
// At Ytab == tabend:     correction = dd * (-100) * 0.01 = -dd → result = dt[tabsiz-1] ✓
// At Ytab == tabend+100: correction = 0               → result = formula only ✓
```

No tidal adjustment for future extrapolation (only tabulated region is adjusted).

## deltat_longterm_morrison_stephenson

swephlib.c:2841–2846

Parabola used as the deep-past baseline in the 2004 and EM2006 models.

```
Ygreg = 2000.0 + (tjd - 2451545.0) / 365.2425
u = (Ygreg - 1820) / 100.0
return (-20 + 32 * u²)   // seconds (NOT divided by 86400 — caller does it)
```

## Historical Model: StephensonMorrison1984

Handled inline in `calc_deltat` (swephlib.c:2656–2668), no separate function.

```
Y = 2000.0 + (tjd - 2451545.0) / 365.25   // Julian year

if Y >= 948.0:   // 948 AD to 1620
    B   = 0.01 * (Y - 2000.0)
    ans = (23.58 * B + 100.3) * B + 101.6    // seconds
else:            // before 948 AD
    B   = 0.01 * (Y - 2000.0) + 3.75         // = 0.01 * (Y - 1625)
    ans = 35.0 * B² + 40.0                   // seconds

*deltat = ans / 86400.0
```

No tidal correction applied.

## Historical Model: Stephenson1997 (deltat_stephenson_morrison_1997_1600)

swephlib.c:2848–2887

Tables: `dt97[]` — 50-year intervals from −500 to 1600.

```
Y = 2000.0 + (tjd - 2451545.0) / 365.25    // Julian year

// Before -500: Stephenson 1997 p.508 parabola (adjusted)
if Y < -500:
    B   = (Y - 1735) * 0.01
    ans = -20 + 35 * B²
    ans = adjust_for_tidacc(ans, Y, tid_acc, SE_TIDAL_26, false)
    // Blend 100-year transition to match table starting value
    if Y >= -600:   // within 100 years of table start
        ans2 = adjust_for_tidacc(dt97[0], -500.0, tid_acc, SE_TIDAL_26, false)
        B3   = (-500 - 1735) * 0.01
        ans3 = -20 + 35 * B3²
        ans3 = adjust_for_tidacc(ans3, Y, tid_acc, SE_TIDAL_26, false)
        dd   = ans3 - ans2
        B    = (Y - (-600)) * 0.01
        ans  = ans - dd * B

// -500 to 1600: linear interpolation within dt97[]
if -500 <= Y < 1600:
    iy = (int)((floor(Y) - (-500)) / 50.0)
    dd = (Y - (-500 + 50 * iy)) / 50.0
    ans = dt97[iy] + (dt97[iy+1] - dt97[iy]) * dd
    ans = adjust_for_tidacc(ans, Y, tid_acc, SE_TIDAL_26, false)

return ans / 86400.0
```

### dt97[] Table (Stephenson & Morrison 1995)

swephlib.c:2523–2533 — `static const short dt97[43]`

- Range: −500 to 1600, step 50 years
- Units: **seconds**
- 43 entries (index 0 = year −500, index 42 = year 1600)

```
idx  year    sec
 0   -500   16800
 1   -450   16000
 2   -400   15300
 3   -350   14600
 4   -300   14000
 5   -250   13400
 6   -200   12800
 7   -150   12200
 8   -100   11600
 9    -50   11100
10      0   10600
11     50   10100
12    100    9600
13    150    9100
14    200    8600
15    250    8200
16    300    7700
17    350    7200
18    400    6700
19    450    6200
20    500    5700
21    550    5200
22    600    4700
23    650    4300
24    700    3800
25    750    3400
26    800    3000
27    850    2600
28    900    2200
29    950    1900
30   1000    1600
31   1050    1350
32   1100    1100
33   1150     900
34   1200     750
35   1250     600
36   1300     470
37   1350     380
38   1400     300
39   1450     230
40   1500     180
41   1550     140
42   1600     110
```

Note: the C comment says "first value for -550 added from Borkowski" — but the array is indexed
from −500 (TAB97_START). The Borkowski comment refers to the formula used *before* −500.

## Historical Model: StephensonMorrison2004 (deltat_stephenson_morrison_2004_1600)

swephlib.c:2890–2933

```
Y = 2000.0 + (tjd - 2451545.0) / 365.2425    // Gregorian year (note: 365.2425)

// Before -1000: long-term parabola (adjusted)
if Y < -1000:
    ans  = deltat_longterm_morrison_stephenson(tjd)   // returns seconds
    ans  = adjust_for_tidacc(ans, Y, tid_acc, SE_TIDAL_26, false)
    // Blend 100-year transition to table start
    if Y >= -1100:
        ans2 = adjust_for_tidacc(dt2[0], -1000.0, tid_acc, SE_TIDAL_26, false)
        tjd0 = (-1000 - 2000) * 365.2425 + 2451545.0
        ans3 = deltat_longterm_morrison_stephenson(tjd0)
        ans3 = adjust_for_tidacc(ans3, Y, tid_acc, SE_TIDAL_26, false)
        dd   = ans3 - ans2
        B    = (Y - (-1100)) * 0.01
        ans  = ans - dd * B

// -1000 to 1600: linear interpolation within dt2[]
// NOTE: uses Julian year for indexing, not Y (which is Gregorian)!
if -1000 <= Y < 1600:
    Yjul = 2000 + (tjd - 2451557.5) / 365.25   // Julian year (2451557.5 = 2000 Jan 13.0)
    iy   = (int)((floor(Yjul) - (-1000)) / 100.0)
    dd   = (Yjul - (-1000 + 100 * iy)) / 100.0
    ans  = dt2[iy] + (dt2[iy+1] - dt2[iy]) * dd
    ans  = adjust_for_tidacc(ans, Y, tid_acc, SE_TIDAL_26, false)

return ans / 86400.0
```

**Note the mixed-year bug:** outer routing uses `Y` (Gregorian), but table indexing uses `Yjul`
(Julian, with base JD 2451557.5 rather than J2000). Reproduce this exactly.

### dt2[] Table (Morrison & Stephenson 2004)

swephlib.c:2504–2511 — `static const short dt2[27]`

- Range: −1000 to 1600, step 100 years
- Units: **seconds**
- 27 entries (index 0 = year −1000, index 26 = year 1600)

```
idx  year    sec
 0  -1000   25400
 1   -900   23700
 2   -800   22000
 3   -700   21000
 4   -600   19040
 5   -500   17190
 6   -400   15530
 7   -300   14080
 8   -200   12790
 9   -100   11640
10      0   10580
11    100    9600
12    200    8640
13    300    7680
14    400    6700
15    500    5710
16    600    4740
17    700    3810
18    800    2960
19    900    2200
20   1000    1570
21   1100    1090
22   1200     740
23   1300     490
24   1400     320
25   1500     200
26   1600     120
```

## Historical Model: StephensonEtc2016 (deltat_stephenson_etc_2016)

swephlib.c:3001–3036

### Cubic Spline Table (dtcf16)

swephlib.c:2943–3000 — `double dtcf16[54][6]`

54 records. Each record: `[jd_beg, jd_end, c0, c1, c2, c3]`

Evaluation: given `tjd` in `[jd_beg, jd_end)`:
```
t  = (tjd - jd_beg) / (jd_end - jd_beg)   // normalized 0..1
dt = c0 + c1*t + c2*t² + c3*t³             // seconds
```

Full table:

```
idx   jd_beg        jd_end       c0          c1          c2          c3        years
 0  1458085.5   1867156.5   20550.593  -21268.478   11863.418   -4541.129   -720.. 400
 1  1867156.5   2086302.5    6604.404   -5981.266    -505.093    1349.609    400..1000
 2  2086302.5   2268923.5    1467.654   -2452.187    2460.927   -1183.759   1000..1500
 3  2268923.5   2305447.5     292.635    -216.322     -43.614      56.681   1500..1600
 4  2305447.5   2323710.5      89.380     -66.754      31.607     -10.497   1600..1650
 5  2323710.5   2349276.5      43.736     -49.043       0.227      15.811   1650..1720
 6  2349276.5   2378496.5      10.730      -1.321      62.250     -52.946   1720..1800
 7  2378496.5   2382148.5      18.714      -4.457      -1.509       2.507   1800..1810
 8  2382148.5   2385800.5      15.255       0.046       6.012      -4.634   1810..1820
 9  2385800.5   2389453.5      16.679      -1.831      -7.889       3.799   1820..1830
10  2389453.5   2393105.5      10.758      -6.211       3.509      -0.388   1830..1840
11  2393105.5   2396758.5       7.668      -0.357       2.345      -0.338   1840..1850
12  2396758.5   2398584.5       9.317       1.659       0.332      -0.932   1850..1855
13  2398584.5   2400410.5      10.376      -0.472      -2.463       1.596   1855..1860
14  2400410.5   2402237.5       9.038      -0.610       2.325      -2.497   1860..1865
15  2402237.5   2404063.5       8.256      -3.450      -5.166       2.729   1865..1870
16  2404063.5   2405889.5       2.369      -5.596       3.020      -0.919   1870..1875
17  2405889.5   2407715.5      -1.126      -2.312       0.264      -0.037   1875..1880
18  2407715.5   2409542.5      -3.211      -1.894       0.154       0.562   1880..1885
19  2409542.5   2411368.5      -4.388       0.101       1.841      -1.438   1885..1890
20  2411368.5   2413194.5      -3.884      -0.531      -2.473       1.870   1890..1895
21  2413194.5   2415020.5      -5.017       0.134       3.138      -0.232   1895..1900
22  2415020.5   2416846.5      -1.977       5.715       2.443      -1.257   1900..1905
23  2416846.5   2418672.5       4.923       6.828      -1.329       0.720   1905..1910
24  2418672.5   2420498.5      11.142       6.330       0.831      -0.825   1910..1915
25  2420498.5   2422324.5      17.479       5.518      -1.643       0.262   1915..1920
26  2422324.5   2424151.5      21.617       3.020      -0.856       0.008   1920..1925
27  2424151.5   2425977.5      23.789       1.333      -0.831       0.127   1925..1930
28  2425977.5   2427803.5      24.418       0.052      -0.449       0.142   1930..1935
29  2427803.5   2429629.5      24.164      -0.419      -0.022       0.702   1935..1940
30  2429629.5   2431456.5      24.426       1.645       2.086      -1.106   1940..1945
31  2431456.5   2433282.5      27.050       2.499      -1.232       0.614   1945..1950
32  2433282.5   2434378.5      28.932       1.127       0.220      -0.277   1950..1953
33  2434378.5   2435473.5      30.002       0.737      -0.610       0.631   1953..1956
34  2435473.5   2436569.5      30.760       1.409       1.282      -0.799   1956..1959
35  2436569.5   2437665.5      32.652       1.577      -1.115       0.507   1959..1962
36  2437665.5   2438761.5      33.621       0.868       0.406       0.199   1962..1965
37  2438761.5   2439856.5      35.093       2.275       1.002      -0.414   1965..1968
38  2439856.5   2440952.5      37.956       3.035      -0.242       0.202   1968..1971
39  2440952.5   2442048.5      40.951       3.157       0.364      -0.229   1971..1974
40  2442048.5   2443144.5      44.244       3.198      -0.323       0.172   1974..1977
41  2443144.5   2444239.5      47.291       3.069       0.193      -0.192   1977..1980
42  2444239.5   2445335.5      50.361       2.878      -0.384       0.081   1980..1983
43  2445335.5   2446431.5      52.936       2.354      -0.140      -0.166   1983..1986
44  2446431.5   2447527.5      54.984       1.577      -0.637       0.448   1986..1989
45  2447527.5   2448622.5      56.373       1.649       0.709      -0.277   1989..1992
46  2448622.5   2449718.5      58.453       2.235      -0.122       0.111   1992..1995
47  2449718.5   2450814.5      60.677       2.324       0.212      -0.315   1995..1998
48  2450814.5   2451910.5      62.899       1.804      -0.732       0.112   1998..2001
49  2451910.5   2453005.5      64.082       0.675      -0.396       0.193   2001..2004
50  2453005.5   2454101.5      64.555       0.463       0.184      -0.008   2004..2007
51  2454101.5   2455197.5      65.194       0.809       0.161      -0.101   2007..2010
52  2455197.5   2456293.5      66.063       0.828      -0.142       0.168   2010..2013
53  2456293.5   2457388.5      66.917       1.046       0.360      -0.282   2013..2016
```

### Algorithm

```
Ygreg = 2000.0 + (tjd - 2451545.0) / 365.2425

irec = -1
for i = 0..53:
    if tjd < dtcf16[i][0]: break   // past all intervals
    if tjd < dtcf16[i][1]:
        irec = i
        break

if irec >= 0:   // within spline range -720 to 2016
    t  = (tjd - dtcf16[irec][0]) / (dtcf16[irec][1] - dtcf16[irec][0])
    dt = c0 + c1*t + c2*t² + c3*t³

elif Ygreg < -720:   // before -720
    t  = (Ygreg - 1825) / 100.0
    dt = -320 + 32.5 * t²
    dt -= 179.7337208    // continuity offset at 1 Jan -720

else:   // future (after last spline segment, Ygreg >= ~2016)
    t  = (Ygreg - 1825) / 100.0
    dt = -320 + 32.5 * t²
    dt += 269.4790417    // continuity offset at 1 Jan 2016

dt = adjust_for_tidacc(dt, Ygreg, tid_acc, SE_TIDAL_STEPHENSON_2016, true)
return dt / 86400.0
```

**Note:** `adjust_after_1955 = true` here because the Stephenson 2016 spline is based on
occultation data alone, not IERS. So the tidal correction applies to ALL epochs including
post-1955.

This function is only called from `calc_deltat` for `tjd < 2435108.5` (before 1955). The
future branch (`Ygreg >= ~2016`) is unreachable via the normal call path.

## Historical Model: EspenakMeeus2006 (deltat_espenak_meeus_1620)

swephlib.c:3038–3084

7 piecewise polynomials covering −∞ to 2005, all in Gregorian year.

```
Ygreg = 2000.0 + (tjd - 2451545.0) / 365.2425

if Ygreg < -500:
    ans = deltat_longterm_morrison_stephenson(tjd)  // parabola, returns seconds

elif Ygreg < 500:
    u   = Ygreg / 100.0
    ans = (((((0.0090316521 * u + 0.022174192) * u - 0.1798452) * u
            - 5.952053) * u + 33.78311) * u - 1014.41) * u + 10583.6

elif Ygreg < 1600:
    u   = (Ygreg - 1000) / 100.0
    ans = (((((0.0083572073 * u - 0.005050998) * u - 0.8503463) * u
            + 0.319781) * u + 71.23472) * u - 556.01) * u + 1574.2

elif Ygreg < 1700:
    u   = Ygreg - 1600
    ans = 120 - 0.9808 * u - 0.01532 * u² + u³ / 7129.0

elif Ygreg < 1800:
    u   = Ygreg - 1700
    ans = (((-u / 1174000.0 + 0.00013336) * u - 0.0059285) * u + 0.1603) * u + 8.83

elif Ygreg < 1860:
    u   = Ygreg - 1800
    ans = ((((((0.000000000875 * u - 0.0000001699) * u + 0.0000121272) * u
            - 0.00037436) * u + 0.0041116) * u + 0.0068612) * u - 0.332447) * u + 13.72

elif Ygreg < 1900:
    u   = Ygreg - 1860
    ans = ((((u / 233174.0 - 0.0004473624) * u + 0.01680668) * u
           - 0.251754) * u + 0.5737) * u + 7.62

elif Ygreg < 1920:
    u   = Ygreg - 1900
    ans = (((-0.000197 * u + 0.0061966) * u - 0.0598939) * u + 1.494119) * u - 2.79

elif Ygreg < 1941:
    u   = Ygreg - 1920
    ans = 21.20 + 0.84493 * u - 0.076100 * u² + 0.0020936 * u³

elif Ygreg < 1961:
    u   = Ygreg - 1950
    ans = 29.07 + 0.407 * u - u² / 233.0 + u³ / 2547.0

elif Ygreg < 1986:
    u   = Ygreg - 1975
    ans = 45.45 + 1.067 * u - u² / 260.0 - u³ / 718.0

elif Ygreg < 2005:
    u   = Ygreg - 2000
    ans = ((((0.00002373599 * u + 0.000651814) * u + 0.0017275) * u
           - 0.060374) * u + 0.3345) * u + 63.86

// else: Ygreg >= 2005 → ans = 0 (C falls through with ans still 0)
// But this function is only called for tjd < 2317746.13 (≈ 1633.74 Gregorian),
// so Ygreg >= 1700 branches are dead code in practice.

ans = adjust_for_tidacc(ans, Ygreg, tid_acc, SE_TIDAL_26, false)
return ans / 86400.0
```

**Polynomial summary table:**

| Range | Offset variable u | Degree |
|---|---|---|
| −∞ to −500 | long-term parabola | 2 |
| −500 to 500 | u = Ygreg/100 | 6 |
| 500 to 1600 | u = (Ygreg−1000)/100 | 6 |
| 1600 to 1700 | u = Ygreg−1600 | 3 |
| 1700 to 1800 | u = Ygreg−1700 | 4 |
| 1800 to 1860 | u = Ygreg−1800 | 7 |
| 1860 to 1900 | u = Ygreg−1860 | 5 |
| 1900 to 1920 | u = Ygreg−1900 | 4 |
| 1920 to 1941 | u = Ygreg−1920 | 3 |
| 1941 to 1961 | u = Ygreg−1950 | 3 |
| 1961 to 1986 | u = Ygreg−1975 | 3 |
| 1986 to 2005 | u = Ygreg−2000 | 5 |

All ans values are in **seconds**.

## Tidal Acceleration Correction (adjust_for_tidacc)

swephlib.c:3143–3151

Corrects ΔT for the difference between the tidal acceleration embedded in the historical
observations and the one used by the target ephemeris.

Formula (AA page K8):
```
adjust_for_tidacc(ans, Y, tid_acc, tid_acc0, adjust_after_1955):
    if Y < 1955.0 || adjust_after_1955:
        B    = Y - 1955.0
        ans += -0.000091 * (tid_acc - tid_acc0) * B²
    return ans
// Units: ans in seconds in, seconds out
```

Where:
- `tid_acc` = tidal acceleration of the target ephemeris (arcsec/cty²)
- `tid_acc0` = tidal acceleration of the reference data set (arcsec/cty²)
- `B = year - 1955.0` — distance from the reference epoch
- Coefficient `−0.000091` has units: seconds / (arcsec/cty² × yr²)

**`adjust_after_1955` flag:** normally `false` (only correct pre-1955 data). Set `true` for
Stephenson 2016 because that model is based on occultation data throughout and does not use
IERS for any epoch.

### Tidal Acceleration Constants

From swephexp.h:478–493:

| Constant | Value (arcsec/cty²) | Notes |
|---|---|---|
| `SE_TIDAL_DE200` | −23.8946 | JPL DE200 |
| `SE_TIDAL_DE403` | −25.580 | JPL DE403/404 |
| `SE_TIDAL_DE404` | −25.580 | |
| `SE_TIDAL_DE405` | −25.826 | JPL DE405/406 |
| `SE_TIDAL_DE406` | −25.826 | |
| `SE_TIDAL_DE421` | −25.85 | JPL DE421/422 |
| `SE_TIDAL_DE422` | −25.85 | |
| `SE_TIDAL_DE430` | −25.82 | JPL DE430 |
| `SE_TIDAL_DE431` | −25.80 | JPL DE431 |
| `SE_TIDAL_DE441` | −25.936 | JPL DE440/441 |
| `SE_TIDAL_26` | −26.0 | Reference value for historical tables |
| `SE_TIDAL_STEPHENSON_2016` | −25.85 | Reference for 2016 spline |
| `SE_TIDAL_DEFAULT` | = `SE_TIDAL_DE431` = −25.80 | Default ephemeris |

**`tid_acc0` parameter values used in calls:**
- Most historical models: `SE_TIDAL_26` (−26.0) — the AA tables assume ndot = −26
- Stephenson 2016: `SE_TIDAL_STEPHENSON_2016` (−25.85)

### Tidal Acceleration Selection (swi_get_tid_acc)

swephlib.c:3198–3240

```
if manual override set: return swed.tid_acc
if iflag & SEFLG_MOSEPH: return SE_TIDAL_DE404, denum=404
if iflag & SEFLG_JPLEPH && file open: denum from jpldenum
if iflag & SEFLG_SWIEPH && file open: denum from sweph_denum
switch denum:
    200 → DE200,  403/404 → DE403,  405/406 → DE405
    421/422 → DE421,  430 → DE430,  431 → DE431
    440/441 → DE441
    default → SE_TIDAL_DEFAULT (DE431), denum = SE_DE_NUMBER
```

For Moshier ephemeris (SEFLG_MOSEPH): `tid_acc = SE_TIDAL_DE404 = −25.580`.
Default/fallback: `tid_acc = SE_TIDAL_DEFAULT = SE_TIDAL_DE431 = −25.80`.

## Model Enum Values

From swephexp.h:600–606:

| Rust variant | C constant | Value |
|---|---|---|
| `StephensonMorrison1984` | `SEMOD_DELTAT_STEPHENSON_MORRISON_1984` | 1 |
| `Stephenson1997` | `SEMOD_DELTAT_STEPHENSON_1997` | 2 |
| `StephensonMorrison2004` | `SEMOD_DELTAT_STEPHENSON_MORRISON_2004` | 3 |
| `EspenakMeeus2006` | `SEMOD_DELTAT_ESPENAK_MEEUS_2006` | 4 |
| `StephensonEtc2016` | `SEMOD_DELTAT_STEPHENSON_ETC_2016` | 5 |

Default: `SEMOD_DELTAT_DEFAULT = SEMOD_DELTAT_STEPHENSON_ETC_2016 = 5`

## Constants Summary

| Name | Value | Units | Source |
|---|---|---|---|
| J2000 | 2451545.0 | JD | sweph.h:67 |
| J1900 | 2415020.0 | JD | sweph.h:69 |
| TABSTART | 1620 | year | swephlib.c:2426 |
| TABEND | 2028 | year | swephlib.c:2427 |
| TABSIZ | 409 | entries | swephlib.c:2428 |
| TABSIZ_SPACE | 509 | entries | swephlib.c:2430 |
| TAB2_SIZ | 27 | entries | swephlib.c:2497 |
| TAB2_START | −1000 | year | swephlib.c:2498 |
| TAB2_END | 1600 | year | swephlib.c:2499 |
| TAB2_STEP | 100 | years | swephlib.c:2500 |
| TAB97_SIZ | 43 | entries | swephlib.c:2519 |
| TAB97_START | −500 | year | swephlib.c:2520 |
| TAB97_END | 1600 | year | swephlib.c:2521 |
| TAB97_STEP | 50 | years | swephlib.c:2522 |
| NDTCF16 | 54 | spline segments | swephlib.c:2943 |
| JD_2016_boundary | 2435108.5 | JD | swephlib.c:2589 |
| JD_2016_blend_start | 2434108.5 | JD | swephlib.c:2591 |
| JD_EM2006_boundary | 2317746.13090277789 | JD (≈ 1633.74) | swephlib.c:2603 |
| blend_correction | 0.6610218 | seconds | swephlib.c:2592 |
| LTERM_EQUATION_YSTART | 1820 | year | swephlib.c:2501 |
| LTERM_EQUATION_COEFF | 32 | — | swephlib.c:2502 |

## Not Porting

**`init_dt` / `swe_deltat.txt`:** reads additional ΔT values from an external file to extend
the table beyond TABEND. In Rust, the table is static; no file extension. If the table is
sufficient for the use case, skip. If not, provide a different injection mechanism.

**`swe_set_delta_t_userdef`:** user-supplied constant ΔT override (swephlib.c:3176). Skip.
The stateless design means no global override. Expose as an `Option<f64>` on `EphemerisConfig`
if needed.

**`swe_set_tid_acc` / `swe_get_tid_acc`:** global mutable state. `swi_get_tid_acc` logic
(the table lookup by denum) should be ported as a pure function. The manual override path
maps to `EphemerisConfig`.

**Tracing / DEMO paths:** `#if DEMO` printf calls and `#ifdef TRACE` blocks throughout.
Skip entirely.

## v2.10.04 changes

Delta between C `v2.10.3bfinal` and `v2.10.04` (source: `git diff v2.10.3bfinal v2.10.04 -- swephlib.c swephexp.h sweph.h`).
All line numbers in THIS section are `swephlib.c` at tag `v2.10.04` (read via `git show v2.10.04:swephlib.c`; the
`swisseph-latest` working tree is dirty, so always use the tag). **Line numbers in the older sections above and in the Function
Map (other than the rows marked v2.10.04) refer to the older C version and are shifted by roughly +10..+250 lines** in v2.10.04.
v2.10.04 new line numbers for existing functions: `calc_deltat` 2554–2725, `swe_deltat_ex` 2728–2737, `swe_deltat` 2740–2744,
`deltat_aa` 2761–2868, `deltat_longterm_morrison_stephenson` 2870–2875, `deltat_stephenson_morrison_1997_1600` 2877–2916,
`deltat_stephenson_morrison_2004_1600` 2919–2962, `deltat_stephenson_etc_2020` 3044–3093 (NEW), `deltat_stephenson_etc_2016` 3161–3196,
`deltat_espenak_meeus_1620` 3198–3244, `init_dt` 3249–3282, `adjust_for_tidacc` 3316–3334, `swe_get_tid_acc` 3337–3340,
`swe_set_tid_acc` 3348–3357, `swe_set_delta_t_userdef` 3359–3367, `swi_get_tid_acc` 3381–3423, `swi_set_tid_acc` 3425–3451,
`swe_set_astro_models` 4376+, `get_deltat_model` 4485+, `bessel` 2005–2068.

Summary: new delta-T model `SEMOD_DELTAT_STEPHENSON_ETC_2020` (id 6, Morrison/Stephenson/Hohenkerk/Zawilski 2020 addendum), now the
**default**; new tidal constant; corrected `adjust_for_tidacc` formula (affects ALL models); dt[] table extended to 2033 and revised;
default tidal accel / default DE number moved to DE441; `AMODELS_SE_2_1004` preset.

### 1. `deltat_stephenson_etc_2020` (swephlib.c:3044–3093)

Forward decl at line 96: `static double deltat_stephenson_etc_2020(double tjd, double tid_acc);`. `tjd` is UT. Returns days.
Header comment (lines 2964–2977): coefficients are the spline from the "Addendum 2020" paper; per Jon Giorgini (mail 8 Oct 2026)
year numbers are UT/mean solar time, Julian calendar before 1582, Gregorian after; year numbers were replaced by JD by D. Koch.
Data are based on lunar tidal acceleration -25.82 (DE430); JPL uses -25.937; compensated by `adjust_for_tidacc(... SE_TIDAL_STEPHENSON_2020 ...)`.

iyear: `swe_revjul(tjd, gregflag, &iyear, &imon, &iday, &dhut)` with `gregflag = SE_GREG_CAL`, switched to `SE_JUL_CAL` if `tjd < 2299160.5`.
iyear is used ONLY for the pre-table branch (`iyear < -720`). `dyear` is the plain Julian-year decimal `2000.0 + (tjd - J2000)/365.25`
(NOT Gregorian-year as in the 2016 function, which uses Ygreg) and is what is passed to `adjust_for_tidacc`.
Table loop: linear search, first i with `tjd < dtcf20[i][1]` and `tjd >= dtcf20[i][0]` wins (if `tjd < dtcf20[i][0]` the loop breaks with irec=-1).
Pre-table: Horizons parabola `65.62 + 31.351922682 * t*t`, `t = (tjd - 2387627.5)/36525.0`. Final `else` (future) branch is dead code.
adjust call: `adjust_for_tidacc(dt, dyear, tid_acc, SE_TIDAL_STEPHENSON_2020, TRUE)` then `dt /= 86400.0`.
Note: the table covers only up to JD 2458484.5 (2019-01-01); the function is only called for `tjd < 2437665.5` (1962), see section 3.

```c
static double deltat_stephenson_etc_2020(double tjd, double tid_acc)
{
  double t, dt, dyear;
  int i, irec = -1, iyear, imon, iday; double dhut;
  int gregflag = SE_GREG_CAL;
  if (tjd < 2299160.5)
    gregflag = SE_JUL_CAL;
  swe_revjul(tjd, gregflag, &iyear, &imon, &iday, &dhut);
  dyear = 2000.0 + (tjd - J2000)/365.25;
  // after the year -720 get value from spline curve
  for (i = 0; i < NDTCF20; i++) {
    if (tjd < dtcf20[i][0]) break;
    if (tjd < dtcf20[i][1]) {
      irec = i;
      break;
    }
  }
  if (irec >= 0) {
    t = (tjd - dtcf20[irec][0]) / (dtcf20[irec][1] - dtcf20[irec][0]);
    dt = dtcf20[irec][2] + dtcf20[irec][3] * t + dtcf20[irec][4] * t * t + dtcf20[irec][5] * t * t * t;
#if 0 // can be used to find the correction to make curve continuous in 720
    double t2 = (dyear - 1825) / 100.0;
    double dt2 = 65 + 31.351922682 * t2 * t2;
    printf("dt2-dt= %.7f - %.7f = %.7f\n", dt2, dt, dt2-dt);
#endif
  // for earlier epochs, use long term parabola
  } else if (iyear < -720) {
    // formula used by horizons according to Horizons manual: 
    // https://ssd.jpl.nasa.gov/horizons/manual.html#frames
    // T = Julian centuries since 1825 Jan 1.0 (JD 2387627.5), as in Horizons;
    // agrees with Horizons within 0.001 s and meets the curve above at -720
    // within 0.001 s (A. Treindl, D. Koch, 25 Nov 2026)
    t = (tjd - 2387627.5) / 36525.0;
    dt = 65.62 + 31.351922682 * t * t;
  // future
  // we never come into this bracket; future is handled in function deltat_aa().
  } else {
    t = (dyear - 1825) / 100.0;
    dt = -320 + 32.5 * t * t; // from Stephenson & alii 2016
    //dt += 269.4790417; // to make curve continous on 1 Jan 2019 (D. Koch)
  }
  /* The parameter adjust_after_1955 must be TRUE here, because the 
   * Stephenson 2020 curve is based on occultation data alone, 
   * not on IERS data.
   * Note, however, the current function deltat_stephenson_etc_2020()
   * is called only for dates before 1 Jan 1962. */
  dt = adjust_for_tidacc(dt, dyear, tid_acc, SE_TIDAL_STEPHENSON_2020, TRUE);
  dt /= 86400.0;
  return dt;
}
```

### 2. `dtcf20` table (swephlib.c:2979–end)

58 rows (`NDTCF20 58`), 6 columns: `{jd_start, jd_end, a0, a1, a2, a3}`; `dt = a0 + a1*t + a2*t^2 + a3*t^3` seconds, `t = (tjd - jd_start)/(jd_end - jd_start)`.
Covers years -720 to 2019 (JD 1458077.5 .. 2458484.5). Non-static global `double dtcf20[NDTCF20][6]`. The `#if 1 ... #else #endif` wrapper is irrelevant.

```c
#define NDTCF20 58 
double dtcf20[NDTCF20][6] =
{
#if 1
/*1*/ {1458077.5, 1684532.5, 20371.848, -9999.586, 776.247, 409.160}, /* years -720 to -100 */
/*2*/ {1684532.5, 1867157.5, 11557.668, -5822.270, 1303.151, -503.433}, /* years -100 to 400 */
/*3*/ {1867157.5, 2086307.5, 6535.116, -5671.519, -298.291, 1085.087}, /* years 400 to 1000 */
/*4*/ {2086307.5, 2141095.5, 1650.393, -753.210, 184.811, -25.346}, /* years 1000 to 1150 */
/*5*/ {2141095.5, 2195882.5, 1056.647, -459.628, 108.771, -24.641}, /* years 1150 to 1300 */
/*6*/ {2195882.5, 2268932.5, 681.149, -421.345, 61.953, -29.414}, /* years 1300 to 1500 */
/*7*/ {2268932.5, 2305447.5, 292.343, -192.841, -6.572, 16.197}, /* years 1500 to 1600 */
/*8*/ {2305447.5, 2323710.5, 109.127, -78.697, 10.505, 3.018}, /* years 1600 to 1650 */
/*9*/ {2323710.5, 2349276.5, 43.952, -68.089, 38.333, -2.127}, /* years 1650 to 1720 */
/*10*/ {2349276.5, 2378496.5, 12.068, 2.507, 41.731, -37.939}, /* years 1720 to 1800 */
/*11*/ {2378496.5, 2382148.5, 18.367, -3.481, -1.126, 1.918}, /* years 1800 to 1810 */
/*12*/ {2382148.5, 2385800.5, 15.678, 0.021, 4.629, -3.812}, /* years 1810 to 1820 */
/*13*/ {2385800.5, 2389453.5, 16.516, -2.157, -6.806, 3.250}, /* years 1820 to 1830 */
/*14*/ {2389453.5, 2393105.5, 10.804, -6.018, 2.944, -0.096}, /* years 1830 to 1840 */
/*15*/ {2393105.5, 2396758.5, 7.634, -0.416, 2.658, -0.539}, /* years 1840 to 1850 */
/*16*/ {2396758.5, 2398584.5, 9.338, 1.642, 0.261, -0.883}, /* years 1850 to 1855 */
/*17*/ {2398584.5, 2400410.5, 10.357, -0.486, -2.389, 1.558}, /* years 1855 to 1860 */
/*18*/ {2400410.5, 2402237.5, 9.040, -0.591, 2.284, -2.477}, /* years 1860 to 1865 */
/*19*/ {2402237.5, 2404063.5, 8.255, -3.456, -5.148, 2.720}, /* years 1865 to 1870 */
/*20*/ {2404063.5, 2405889.5, 2.371, -5.593, 3.011, -0.914}, /* years 1870 to 1875 */
/*21*/ {2405889.5, 2407715.5, -1.126, -2.314, 0.269, -0.039}, /* years 1875 to 1880 */
/*22*/ {2407715.5, 2409542.5, -3.210, -1.893, 0.152, 0.563}, /* years 1880 to 1885 */
/*23*/ {2409542.5, 2411368.5, -4.388, 0.101, 1.842, -1.438}, /* years 1885 to 1890 */
/*24*/ {2411368.5, 2413194.5, -3.884, -0.531, -2.474, 1.871}, /* years 1890 to 1895 */
/*25*/ {2413194.5, 2415020.5, -5.017, 0.134, 3.138, -0.232}, /* years 1895 to 1900 */
/*26*/ {2415020.5, 2416846.5, -1.977, 5.715, 2.443, -1.257}, /* years 1900 to 1905 */
/*27*/ {2416846.5, 2418672.5, 4.923, 6.828, -1.329, 0.720}, /* years 1905 to 1910 */
/*28*/ {2418672.5, 2420498.5, 11.142, 6.330, 0.831, -0.825}, /* years 1910 to 1915 */
/*29*/ {2420498.5, 2422324.5, 17.479, 5.518, -1.643, 0.262}, /* years 1915 to 1920 */
/*30*/ {2422324.5, 2424151.5, 21.617, 3.020, -0.856, 0.008}, /* years 1920 to 1925 */
/*31*/ {2424151.5, 2425977.5, 23.789, 1.333, -0.831, 0.127}, /* years 1925 to 1930 */
/*32*/ {2425977.5, 2427803.5, 24.418, 0.052, -0.449, 0.142}, /* years 1930 to 1935 */
/*33*/ {2427803.5, 2429629.5, 24.164, -0.419, -0.022, 0.702}, /* years 1935 to 1940 */
/*34*/ {2429629.5, 2431456.5, 24.426, 1.645, 2.086, -1.106}, /* years 1940 to 1945 */
/*35*/ {2431456.5, 2433282.5, 27.050, 2.499, -1.232, 0.614}, /* years 1945 to 1950 */
/*36*/ {2433282.5, 2434378.5, 28.932, 1.127, 0.220, -0.277}, /* years 1950 to 1953 */
/*37*/ {2434378.5, 2435473.5, 30.002, 0.737, -0.610, 0.631}, /* years 1953 to 1956 */
/*38*/ {2435473.5, 2436569.5, 30.760, 1.409, 1.282, -0.799}, /* years 1956 to 1959 */
/*39*/ {2436569.5, 2437665.5, 32.652, 1.577, -1.115, 0.507}, /* years 1959 to 1962 */
/*40*/ {2437665.5, 2438761.5, 33.621, 0.868, 0.406, 0.199}, /* years 1962 to 1965 */
/*41*/ {2438761.5, 2439856.5, 35.093, 2.275, 1.002, -0.414}, /* years 1965 to 1968 */
/*42*/ {2439856.5, 2440952.5, 37.956, 3.035, -0.242, 0.202}, /* years 1968 to 1971 */
/*43*/ {2440952.5, 2442048.5, 40.951, 3.157, 0.364, -0.229}, /* years 1971 to 1974 */
/*44*/ {2442048.5, 2443144.5, 44.244, 3.199, -0.323, 0.172}, /* years 1974 to 1977 */
/*45*/ {2443144.5, 2444239.5, 47.291, 3.069, 0.193, -0.192}, /* years 1977 to 1980 */
/*46*/ {2444239.5, 2445335.5, 50.361, 2.878, -0.384, 0.081}, /* years 1980 to 1983 */
/*47*/ {2445335.5, 2446431.5, 52.936, 2.354, -0.140, -0.165}, /* years 1983 to 1986 */
/*48*/ {2446431.5, 2447527.5, 54.984, 1.577, -0.637, 0.448}, /* years 1986 to 1989 */
/*49*/ {2447527.5, 2448622.5, 56.373, 1.648, 0.708, -0.276}, /* years 1989 to 1992 */
/*50*/ {2448622.5, 2449718.5, 58.453, 2.235, -0.121, 0.110}, /* years 1992 to 1995 */
/*51*/ {2449718.5, 2450814.5, 60.678, 2.324, 0.210, -0.313}, /* years 1995 to 1998 */
/*52*/ {2450814.5, 2451910.5, 62.898, 1.804, -0.729, 0.109}, /* years 1998 to 2001 */
/*53*/ {2451910.5, 2453005.5, 64.083, 0.674, -0.402, 0.199}, /* years 2001 to 2004 */
/*54*/ {2453005.5, 2454101.5, 64.553, 0.466, 0.194, -0.017}, /* years 2004 to 2007 */
/*55*/ {2454101.5, 2455197.5, 65.197, 0.804, 0.144, -0.084}, /* years 2007 to 2010 */
/*56*/ {2455197.5, 2456293.5, 66.061, 0.839, -0.109, 0.128}, /* years 2010 to 2013 */
/*57*/ {2456293.5, 2457388.5, 66.920, 1.007, 0.277, -0.095}, /* years 2013 to 2016 */
/*58*/ {2457388.5, 2458484.5, 68.109, 1.277, -0.007, -0.139}, /* years 2016 to 2019 */
#else
#endif
};
```

### 3. `calc_deltat` changes (swephlib.c:2554–2725)

Unchanged preamble (for context): `if (deltat_model == 0) deltat_model = SEMOD_DELTAT_DEFAULT;` — and SEMOD_DELTAT_DEFAULT is now 6 (see section 7).
The new 2020 branch is inserted at line 2587–2602, **immediately after** `Y`/`Ygreg` are computed and **before** the 2016 branch
(line 2604+), i.e. it is the first model branch tested. The 2016 branch (before 1955) and all later branches (user-defined, other
models, `deltat_aa`, etc.) are unchanged except for comment text. Because the 2020 branch returns early, for model 6 and tjd >= 1962-01-01 the
flow falls through to the same later branches as model 5 (`deltat_aa` for 1620+/table, where model 6 is treated like model 5, see section 4).

New code (v2.10.04):

```c
  /* Model for epochs before 1962, currently default in Swiss Ephemeris:
   * Morrison/Stephenson/Hohenkerk/Zawilski 2021. 
   * (we switch over to Astronomical Almanac K8-K9 and IERS at 1 Jan. 1962. 
   * To make the curve continuous we apply some linear term over 
   * 1000 days before this date.)
   * These data of Delta T are based on ancient, medieval, and modern observations 
   * of eclipses and occultations.
   * For more recent data we use the data provided by IERS 
   * (or Astronomical Almanac K8-K9).
   */
  if (deltat_model == SEMOD_DELTAT_STEPHENSON_ETC_2020 && tjd < 2437665.5) { // 1 Jan. 1962
    *deltat = deltat_stephenson_etc_2020(tjd, tid_acc);
    if (1 && tjd >= 2436665.5) {
      *deltat += (1.0 - (2437665.5 - tjd) / 1000.0) * 0.379071 / 86400.0;
    }
    return iflag;
  }
```

Note the blend: the linear ramp covers the 1000 days before 1962-01-01 (JD 2436665.5..2437665.5), amplitude 0.379071 s, `1 &&` is a no-op.
Compare with the (unchanged logic, comment-only changes) 2016 branch, which sits directly after:

```c
  /* Model for epochs before 1955:
   * Stephenson/Morrison/Hohenkerk 2016 
   * (we switch over to Astronomical Almanac K8-K9 and IERS at 1 Jan. 1955. 
   * To make the curve continuous we apply some linear term over 
   * 1000 days before this date.)
   * These data of Delta T are based on ancient, medieval, and modern 
   * observations of eclipses and occultations.
   * Values of Deltat T before 1955 depend on this kind of observations.
   * For more recent data we use the data provided by IERS 
   * (or Astronomical Almanac K8-K9).
   */
  if (deltat_model == SEMOD_DELTAT_STEPHENSON_ETC_2016 && tjd < 2435108.5) { // 1 Jan. 1955
    *deltat = deltat_stephenson_etc_2016(tjd, tid_acc);
    if (tjd >= 2434108.5) {
      *deltat += (1.0 - (2435108.5 - tjd) / 1000.0) * 0.6610218 / 86400.0;
    }
    return iflag;
  }
  /* Model used SE 1.77 - 2.05.01, for epochs before 1633:
```

Old text of the 2016 branch (v2.10.3bfinal): comment said "Model for epochs before 1955, currently default in Swiss Ephemeris"
and the condition line was
`if (deltat_model == SEMOD_DELTAT_STEPHENSON_ETC_2016 && tjd < 2435108.5) { // tjd < 2432521.453645833) {`
(JD 2435108.5 is unchanged; only the trailing comment became `// 1 Jan. 1955`).
Other changed lines in calc_deltat: none (only comments). `swe_deltat_ex` and `swe_deltat` just gained a `/* tjd is UT */` comment.

### 4. `deltat_aa` (swephlib.c:2761–2868) future/extrapolation branch

Model 6 shares the 2016 cubic extrapolation. Before (v2.10.3bfinal):

```c
  if (deltat_model == SEMOD_DELTAT_STEPHENSON_ETC_2016) {
```

After (v2.10.04, line 2835–2836):

```c
  if (deltat_model == SEMOD_DELTAT_STEPHENSON_ETC_2016 
   || deltat_model == SEMOD_DELTAT_STEPHENSON_ETC_2020) {
```

Body unchanged (`B = Y-2000; Y<2500: ans = B*B*B*121.0/30000000.0 + B*B/1250.0 + B*521.0/3000.0 + 64.0; B2 = tabend-2000; ans2 = same formula at B2;
else parabola B=0.01*(Y-2000); ans=B*B*32.5+42.5`; then slow transition `if (Y <= tabend+100) { ans3 = dt[tabsiz-1]; dd = ans2-ans3; ans += dd*(Y-(tabend+100))*0.01; }`).
Because TABEND moved 2028 -> 2033 (section 6), `tabend` and the transition window move too. All other models' use of `adjust_for_tidacc(..., SE_TIDAL_26, FALSE)` is unchanged in the call, but the function body changed (section 5).

### 5. `adjust_for_tidacc` (swephlib.c:3316–3334)

Signature unchanged: `static double adjust_for_tidacc(double ans, double Y, double tid_acc, double tid_acc0, AS_BOOL adjust_after_1955)`.

Old body (v2.10.3bfinal):

```c
  double B;
  if( Y < 1955.0 || adjust_after_1955) {
    B = (Y - 1955.0);
    ans += -0.000091 * (tid_acc - tid_acc0) * B * B;
  }
  return ans;
```

New body (v2.10.04; old code kept under `#if 0`):

```c
  double B;
#if 0 
  // simplified AA version, up to SE 2.10.3
  if( Y < 1955.0 || adjust_after_1955) {
    B = (Y - 1955.0);
    ans += -0.000091 * (tid_acc - tid_acc0) * B * B;
  }
#else 
  // correct version, from SE 3.0 and SE 2.10.4 on, according to
  // https://webspace.science.uu.nl/~gent0113/deltat/deltat_modern.htm
  if (Y < 1955.5 || adjust_after_1955) {
    B = (Y - 1955.5);
    ans += -0.000091072 * (tid_acc - tid_acc0) * B * B;
  }
#endif
  return ans;
```

Changes: pivot 1955.0 -> 1955.5, coefficient 0.000091 -> 0.000091072 (per the UU note: dT -= 0.91072*(n'+26)*u^2, u in centuries since 1955.5). This affects every model that calls it, including models 1-5 (bit-for-bit differences from v2.10.3).

### 6. `dt[]` table (TABSTART 1620; TABEND 2028 -> 2033)

```
#define TABEND 		2028      (old, line 2427)   ->   #define TABEND 		2033   (new, line 2433)
```
TABSIZ = TABEND-TABSTART+1 = 414 (old 409). `TABSIZ_SPACE = TABSIZ+100`. Header comment "Last update of table dt[]: Dieter Koch, 18 dec 2013" -> "18 Oct 2026".
Values before 2020 unchanged (only the comment `2010.0 - 2018.0` -> `2010.0 - 2019.0`; the 10 values 2010-2019 are identical).

Old rows from 2010 on:

```c
/* 2010.0 - 2018.0 */
66.0699, 66.3246, 66.6030, 66.9069, 67.2810, 67.6439, 68.1024, 68.5927, 68.9676, 69.2202,
/* 2020.0 - 2023.0        */
69.3612, 69.3593, 69.2945, 69.1833, 
/* Extrapolated values: 
 * 2024 - 2028 */
                                     69.10,   69.00,   68.90,   68.80,   68.80,
};
```

New rows from 2010 on (lines 2494–2504):

```c
/* 2010.0 - 2019.0 */
66.0699, 66.3246, 66.6030, 66.9069, 67.2810, 67.6439, 68.1024, 68.5927, 68.9676, 69.2202,
/* recent values (from https://maia.usno.navy.mil/ser7/deltat.data): */
/* 2020.0 - 2025.0        */
69.3612, 69.3594, 69.2945, 69.2093, 69.1752, 69.1377, 
/* extrapolated values, preliminary (from https://maia.usno.navy.mil/ser7/deltat.preds): 
 * 2026.0 - 2029.0 */
                                                       69.05,   69.14,   69.34,  69.63,
/* 2030.0 - 2033.0 */
69.97,   70.32,   70.62,   70.98,
};
```

Changed values: 2021 69.3593 -> 69.3594; 2023 69.1833 -> 69.2093; new 2024 69.1752, 2025 69.1377; extrapolated 2026-2033 are 69.05, 69.14, 69.34, 69.63, 69.97, 70.32, 70.62, 70.98 (old 2024-2028: 69.10, 69.00, 68.90, 68.80, 68.80).
Data ends at TABEND=2033; 2020..2025 are "recent values", 2026+ "preliminary extrapolated".

### 7. swephexp.h / sweph.h defines (old -> new)

```c
/* swephexp.h */
#define SE_DE_NUMBER    431                       ->  #define SE_DE_NUMBER    441
(new)                                                 #define SE3_DE_NUMBER   441
(new)                                                 #define SE_FNAME_DE441  "de441.eph"
#define SE_FNAME_DFT    SE_FNAME_DE431            ->  #define SE_FNAME_DFT    SE_FNAME_DE441
#define SE_FNAME_DFT2   SE_FNAME_DE406            ->  (removed) replaced by #define SE_FNAME_DFT3    SE_FNAME_DE441
#define SE_EPHE_PATH    ".:/users/ephe2/:/users/ephe/"  ->  #define SE_EPHE_PATH    ".:/home/ephe/"   (non-MSDOS)
#define SE_TIDAL_DE441          (-25.936)   /* unpublished value, from email ... */  ->  same value, comment reworded ("from an email by Jon Giorgini to DK on 11 Apr 2021")
(new)  #define SE_TIDAL_STEPHENSON_2020           (-25.82) /* mail from Jon Giorgini to DK on 8-Oct-2026 */
#define SE_TIDAL_DEFAULT        SE_TIDAL_DE431    ->  #define SE_TIDAL_DEFAULT        SE_TIDAL_DE441     (-25.80 -> -25.936)
#define SEMOD_NDELTAT		5                     ->  #define SEMOD_NDELTAT		6
(new)  #define SEMOD_DELTAT_STEPHENSON_ETC_2020   6
#define SEMOD_DELTAT_DEFAULT   SEMOD_DELTAT_STEPHENSON_ETC_2016  ->  #define SEMOD_DELTAT_DEFAULT   SEMOD_DELTAT_STEPHENSON_ETC_2020
(new decl) ext_def(int32) swe_get_denum(void);
/* unchanged: SE_TIDAL_STEPHENSON_2016 (-25.85), SE_TIDAL_26, SE_TIDAL_MOSEPH = SE_TIDAL_DE404, SE_TIDAL_SWIEPH = SE_TIDAL_DEFAULT, SE_TIDAL_AUTOMATIC 999999 */

/* sweph.h */
#define SE_VERSION      "2.10.03"  ->  #define SE_VERSION      "2.10.04"
(new)  #define SE3_FILE_SUFFIX	"se3"
(new fields in struct file_data) double tnom0; double tnom1;  /* dates this open file serves, [tnom0, tnom1) -- nominal range with first-day rule */
```

Consequence: `SE_TIDAL_DEFAULT` is used by `swe_set_tid_acc(SE_TIDAL_AUTOMATIC)` (line 3351) and the `default:` case of `swi_get_tid_acc` (line 3418:
`default: denum = SE_DE_NUMBER; *tid_acc = SE_TIDAL_DEFAULT; break;`) -> unknown denum now yields denumret=441 and tid_acc=-25.936 (was 431 / -25.80).
The switch in `swi_get_tid_acc` itself is textually unchanged (cases 200..441, `440` and `441` both map to `SE_TIDAL_DE441`).

### 8. `swe_set_astro_models` / presets / model names

Delta-T model list in the big comment (line 4336): added `D6 SEMOD_DELTAT_STEPHENSON_ETC_2020`.
New preset (line 4375): `# define AMODELS_SE_2_1004  "6,9,9,4,3,0,0,4"` (existing: `AMODELS_SE_2_06 "5,9,9,4,3,0,0,4"`, `AMODELS_SE_2_00 "4,9,9,4,3,0,0,4"`; only the first field, delta-T, differs from 2_06).

Changed body (v2.10.04, lines 4383–4397); old version for reference below:

```c
  } else if (*samod == '\0' || strncmp(samod, "SE", 2) == 0) {
    strncpy(s, samod, 20);
    s[20] = '\0';
    if (*s == '\0')
      sprintf(s, "SE%s", SE_VERSION);
    if ((sp = strchr(s + 5, '.')) != NULL)  // remove second '.' in "SE2.05.01"
      swi_strcpy(sp, sp+1);
    if ((sp = strchr(s + 5, 'b')) != NULL)  // remove 'b' in "SE2.05.02b04"
      swi_strcpy(sp, sp+1);
    dversion = atof(s + 2);
//    if (dversion == 0)
//      dversion = atof(SE_VERSION);
    if (dversion >= 2.1004) {
      set_astro_models(AMODELS_SE_2_1004);
    } else if (dversion >= 2.06) {
      set_astro_models(AMODELS_SE_2_06);
    } else if (dversion >= 2.01) {
```

Old (v2.10.3bfinal):

```c
    strncpy(s, samod, 20);
    s[20] = '\0';
    if ((sp = strchr(s + 5, '.')) != NULL)  // remove second '.' in "SE2.05.01"
      swi_strcpy(sp, sp+1);
    if ((sp = strchr(s + 5, 'b')) != NULL)  // remove 'b' in "SE2.05.02b04"
      swi_strcpy(sp, sp+1);
    dversion = atof(s + 2);
    if (dversion == 0)
      dversion = atof(SE_VERSION);
    if (dversion >= 2.06) {
      set_astro_models(AMODELS_SE_2_06);
```

Semantics: an empty string now becomes `"SE" SE_VERSION` = `"SE2.10.04"` BEFORE the dot/'b' stripping, so `dversion = 2.1004` -> `AMODELS_SE_2_1004`
(was: empty -> dversion 0 -> atof(SE_VERSION)=2.10 (atof stops at 2nd '.') -> >= 2.06 -> `AMODELS_SE_2_06`). The `dversion == 0` fallback is commented out, so a non-numeric
`"SExxx"` string gives dversion 0 and falls to the last (oldest) `else` branch. Version thresholds: >= 2.1004 -> 2_1004; >= 2.06 -> 2_06; >= 2.01 -> 2_00; (older branches unchanged).
Note "SE2.10.03" parses to 2.1003 (< 2.1004) -> 2_06 preset (delta-T model 5).

`get_deltat_model` (line 4485): new case (after the ETC_2016 case, which returns "Stephenson/Morrison/Hohenkerk 2016 (before 1955)"):

```c
    case SEMOD_DELTAT_STEPHENSON_ETC_2020:  
    strcpy(s, "Morrison/Stephenson/Hohenkerk/Zawilski 2020 (before 1962)");
    break;
```

### 9. Other delta-T / tid_acc related changes in the diff

- `swi_get_tid_acc`, `swi_set_tid_acc`, `swe_get_tid_acc`, `swe_set_tid_acc`, `swe_set_delta_t_userdef`, `init_dt`: **no textual change** in swephlib.c; behaviour changes only via `SE_TIDAL_DEFAULT`/`SE_DE_NUMBER` macros (section 7).
- `swe_deltat_ex`, `swe_deltat`: comment `/* tjd is UT */` only.
- Comment-block update in swephlib.c above `deltat_aa` (new reference to the 2020 Addendum) and above `adjust_for_tidacc` (UU note dated 22-mar-2026).
- Unrelated whitespace-only edits in `split_deg_nakshatra` / `swe_split_deg` comments.
- New `swe_get_denum(void)` declaration in swephexp.h (definition is not in swephlib.c; not delta-T).
- No other delta-T-related changes in swephlib.c / swephexp.h / sweph.h.

## External delta-T file (init_dt)

swephlib.c:3249–3293 (oracle 255717a; TABEND 2033, TABSIZ 414, TABSIZ_SPACE 514). Ported in
`src/deltat/table.rs` (swisseph-rs/215).

- Called only from `deltat_aa` (swephlib.c:2768). Guarded by `swed.init_dt_done`, which is set on
  the first call and **never reset** (not by `swe_close`, not by `swe_set_ephe_path`): the file is
  read once per process, from the ephe path in effect at the first table lookup.
- Opens `swe_deltat.txt`, else `sedeltat.txt`, via `swi_fopen(-1, name, swed.ephepath, NULL)`.
  Missing file: silent, returns TABSIZ.
- Per `fgets` line (AS_MAXCH buffer): skip leading ' '/'\t'; skip the line if the next char is
  '#' or '\n'. `year = atoi(s)` (whole line); `tab_index = year - 1620`; skipped if
  `>= TABSIZ_SPACE`. **No lower bound check** — a negative index (e.g. a '\r'-only or
  non-numeric line, atoi → 0) is an out-of-bounds write; the port ignores such lines.
  Value: `sp += 4` from the first non-blank char (fixed 4-byte year width, regardless of the
  digits actually present), skip ' '/'\t', `dt[tab_index] = atof(sp)`.
- Table size (computed on every call): `tabsiz` = first index `i >= 2001-1620` (381) with
  `dt[i] == 0`, else TABSIZ_SPACE. A gap or a zero value after 2000 truncates the table there.
  `tabend = 1620 + tabsiz - 1` moves the Bessel guards and the start/anchor (`dt[tabsiz-1]`) of
  the future extrapolation + 100-year blend.
- History dependence: the 1600–1620 blends of the 1997/2004 models read `dt[0]` without calling
  `init_dt`, so a file override of 1620 is visible there only after some earlier table lookup.
  The stateless port always uses the loaded table.
