/* golden-oracle: split (Moshier + Swiss/JPL cases, tests/c-gen/golden_split.h) */
/* golden-oracle-files: se2 pending swisseph-rs/226,238 (SE3: delta T table/2027 value, tid acc for the -1 sentinel D20) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "swephexp.h"
#include "golden_split.h"
#include "swephlib.h"
#include "sweph.h"

/* Model indices for swe_set_astro_models string:
 * 0=delta_t, 1=prec_longterm, 2=prec_shortterm, 3=nutation,
 * 4=bias, 5=jplhor_mode, 6=jplhora_mode, 7=sidt
 */

static void set_deltat_model(int dt_model) {
    char buf[64];
    swe_close();
    swe_set_ephe_path(NULL);
    snprintf(buf, sizeof(buf), "%d,0,0,0,0,0,0,0", dt_model);
    swe_set_astro_models(buf, 0);
}

struct model_info {
    const char *name;
    int id;
};

static struct model_info dt_models[] = {
    {"StephensonMorrison1984", 1},
    {"Stephenson1997", 2},
    {"StephensonMorrison2004", 3},
    {"EspenakMeeus2006", 4},
    {"StephensonEtc2016", 5},
    {"StephensonEtc2020", 6},
};
static int n_dt_models = sizeof(dt_models) / sizeof(dt_models[0]);

/* Test epochs spanning all year ranges */
static double test_epochs[] = {
    /* Deep past (before -1000) */
    625000.5,           /* ~-3100 (Moshier start) */
    990575.5,           /* ~-2100 */
    1356175.5,          /* ~-1100 */

    /* Historical range (-1000 to -500) */
    1356200.5,          /* just past -1100 */
    1500000.5,          /* ~-707 */
    1538395.5,          /* ~-602 */
    1541700.5,          /* ~-593 */
    1574945.5,          /* ~-502 */

    /* Historical range (-500 to 1600) */
    1575000.5,          /* ~-500 */
    1757583.5,          /* ~0 */
    2086302.5,          /* ~1000 */
    2159557.5,          /* ~1200.5 */
    2268923.5,          /* ~1500 */
    2299160.5,          /* Gregorian reform */

    /* Blend zone 1600-1620 */
    2305447.5,          /* ~1600 */
    2310000.5,          /* ~1612 */
    2312447.5,          /* ~1619 */

    /* Tabulated range: boundaries + interior */
    2312814.5,          /* 1620.0 (TABSTART) */
    2312815.5,          /* 1620 + 1 day */
    2313179.5,          /* ~1621.0 */
    2313544.5,          /* ~1622.0 */
    2313909.5,          /* ~1623.0 */

    /* Tabulated range: interior fractional years */
    2415020.0,          /* ~1899.998 (J1900) */
    2433282.5,          /* ~1950.0 (B1950) */
    2451545.0,          /* 2000.0 (J2000) */
    2451545.5,          /* J2000 + 0.5 day */
    2451727.25,         /* ~2000.5 */
    2460000.0,          /* ~2023.13 */

    /* Near tabulated end */
    2461788.5,          /* ~2028.0 (near TABEND) */

    /* Stephenson 2016 blend zone around JD 2435108.5 */
    2434108.5,          /* blend start */
    2434600.5,          /* mid-blend */
    2435100.5,          /* near blend end */
    2435108.5,          /* blend end boundary */
    2435110.5,          /* just past blend */

    /* Future extrapolation */
    2470000.5,          /* ~2050 */
    2488070.0,          /* ~2100 */
    2524595.0,          /* ~2200 */
    2561120.0,          /* ~2300 */
    2634370.0,          /* ~2500 */
    2670895.0,          /* ~2600 */

    /* Stephenson 2020: -720 junction (dtcf20 start / Horizons parabola) */
    1458070.5,          /* just before table start, iyear -721 */
    1458077.5,          /* dtcf20 start */
    1458078.5,          /* just after */

    /* adjust_for_tidacc pivot: Julian year 1955.5 */
    2435290.375,        /* 1 day before */
    2435291.375,        /* exactly 1955.5 */
    2435292.375,        /* 1 day after */

    /* Stephenson 2020 blend zone before 1 Jan 1962 (JD 2437665.5) */
    2436665.5,          /* blend start */
    2437165.5,          /* mid-blend */
    2437665.0,          /* just before switch */
    2437665.5,          /* switch to tables */
    2437666.5,          /* just past */

    /* TABEND 2033 and transition window */
    2463598.5,          /* ~2033.0 */
    2463963.5,          /* ~2034.0 */
    2500124.5,          /* ~2133 (end of 100-year blend) */

    /* Espenak-Meeus boundary */
    2317746.13090277789, /* exact EM2006 boundary */
    2317740.5,          /* just before */
    2317750.5,          /* just after */
};
static int n_epochs = sizeof(test_epochs) / sizeof(test_epochs[0]);

int main(void) {
    int i, m;
    int first = 1;
    char serr[256];
    double dt;

    printf("{\n");
    printf("  \"deltat\": [\n");

    /* Pass 0: SEFLG_MOSEPH (tid_acc DE404).
     * Pass 1: iflag -1 sentinel -> SE_TIDAL_DEFAULT (DE441 since 2.10.04),
     * the path the sidereal-time / houses forced-default call sites take. */
    int pass;
    for (pass = 0; pass < 2; pass++) {
        int32 iflag = pass == 0 ? SEFLG_MOSEPH : -1;
        /* Pass 0 is the Moshier half; pass 1 (no ephemeris) the files half. */
        if (pass == 0 ? !gen_moshier() : !gen_files()) continue;
        const char *tidal = pass == 0 ? "moseph" : "default";
        for (m = 0; m < n_dt_models; m++) {
            set_deltat_model(dt_models[m].id);
            for (i = 0; i < n_epochs; i++) {
                double tjd = test_epochs[i];
                dt = swe_deltat_ex(tjd, iflag, serr);
                if (!first) printf(",\n");
                first = 0;
                printf("    {\"model\": \"%s\", \"tidal\": \"%s\", \"tjd\": %.20e, \"expected\": %.20e}",
                       dt_models[m].name, tidal, tjd, dt);
            }
        }
    }

    printf("\n  ]\n");
    printf("}\n");

    return 0;
}
