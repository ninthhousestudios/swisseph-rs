/* golden-oracle: split (Moshier + Swiss cases, tests/c-gen/golden_split.h) */
/* golden-oracle-files: se3 */
/*
 * Generates golden reference data for the 12 fixed-star ayanamsa modes.
 * Tests swe_get_ayanamsa_ex for each mode, plus swe_calc with SEFLG_SIDEREAL
 * for every mode to validate the apply_sidereal path.
 *
 * Each case runs on Moshier (se2 half) and Swiss (files half, SE3: the galactic-centre
 * modes 17, 30, 36, 40 read the built-in ",SgrA*" record, ICRS since SE3 —
 * D49, swisseph-rs/237).
 *
 * Build/run: tools/regen-golden.sh gen_fixstar_ayanamsa
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"
#include "golden_split.h"

static int backends[] = {SEFLG_MOSEPH, SEFLG_SWIEPH};
#define NBACKENDS 2

static int fixed_star_indices[] = {17, 27, 28, 29, 30, 31, 32, 33, 35, 36, 39, 40};
#define NINDICES 12

static double epochs[] = {
    2451545.0,   /* J2000.0 */
    2415020.0,   /* J1900.0 */
    2469807.5,   /* 2050 Jan 1 */
    2086302.5,   /* ~1000 AD */
};
#define NEPOCHS 4

/* Indices to also test via swe_calc with SEFLG_SIDEREAL | SEFLG_SPEED.
 * All 12 modes are exercised so the fixed-star ayanamsa speed path
 * (daya speed feeding apply_sidereal) is covered against C. */
static int calc_indices[] = {17, 27, 28, 29, 30, 31, 32, 33, 35, 36, 39, 40};
#define NCALC_INDICES 12

int main(void) {
    double daya;
    double xx[6];
    char serr[512];
    int retflag;
    int b, i, j;
    int first_outer;

    swe_set_ephe_path("../../ephe");

    printf("{\n");

    /* === ayanamsa cases === */
    printf("  \"ayanamsa\": [\n");
    first_outer = 1;
    for (b = 0; b < NBACKENDS; b++) {
    if (!gen_want(backends[b])) continue;
    for (i = 0; i < NINDICES; i++) {
        int idx = fixed_star_indices[i];
        swe_set_sid_mode(idx, 0.0, 0.0);
        for (j = 0; j < NEPOCHS; j++) {
            double tjd = epochs[j];
            daya = 0.0;
            memset(serr, 0, sizeof(serr));
            retflag = swe_get_ayanamsa_ex(tjd, backends[b], &daya, serr);
            if (!first_outer) printf(",\n");
            first_outer = 0;
            printf("    {\"iflag\": %d, \"idx\": %d, \"tjd\": %.1f, \"daya\": %.17g, \"retflag\": %d}",
                   backends[b], idx, tjd, daya, retflag);
        }
    }
    }
    printf("\n  ],\n");

    /* === calc (SIDEREAL) cases — validate apply_sidereal path === */
    printf("  \"calc\": [\n");
    first_outer = 1;
    for (b = 0; b < NBACKENDS; b++) {
    if (!gen_want(backends[b])) continue;
    for (i = 0; i < NCALC_INDICES; i++) {
        int idx = calc_indices[i];
        swe_set_sid_mode(idx, 0.0, 0.0);
        for (j = 0; j < NEPOCHS; j++) {
            double tjd = epochs[j];
            memset(xx, 0, sizeof(xx));
            memset(serr, 0, sizeof(serr));
            swe_calc(tjd, SE_SUN, backends[b] | SEFLG_SIDEREAL | SEFLG_SPEED, xx, serr);
            if (!first_outer) printf(",\n");
            first_outer = 0;
            printf("    {\"iflag\": %d, \"idx\": %d, \"tjd\": %.1f, \"lon\": %.17g, \"lon_speed\": %.17g}",
                   backends[b], idx, tjd, xx[0], xx[3]);
        }
    }
    }
    printf("\n  ]\n");

    printf("}\n");
    swe_close();
    return 0;
}
