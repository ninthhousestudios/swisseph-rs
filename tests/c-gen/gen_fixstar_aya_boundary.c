/* golden-oracle: se2 pending swisseph-rs/230,231 (SE3: Moon light-time D4-D6, SPEED3 D8; SPEED cases of the other bodies match SE3 since 229) */
/*
 * Golden data for star-based sidereal ayanamsa at .se1 file boundaries
 * (swisseph-rs/182).
 *
 * A star-based ayanamsa (True Citra) calls swe_fixstar from INSIDE swe_calc,
 * so C chooses the .se1 file for the star's Earth/Sun evaluations
 * (including main_planet_bary(tjd - FIXSTAR_DT)) by the outer calc date.
 * Calc dates sit in the first-day window of each sepl file (jd0 + 1 +/- eps),
 * where an inner evaluation and the calc date straddle tfstart + 1.
 *
 * "ayanamsa" cases call swe_get_ayanamsa_ex directly: outside swe_calc there
 * is no tjd_calc, so each inner evaluation chooses by its own date.
 *
 * No swe_close() between cases (C 2.10.04 selection is history-independent).
 *
 * Compile (from tests/c-gen/):
 *   cc -Wall -I../../../swisseph -o gen_fixstar_aya_boundary gen_fixstar_aya_boundary.c \
 *      ../../../swisseph/libswe.a -lm
 * Run:
 *   ./gen_fixstar_aya_boundary > ../golden-data/fixstar_aya_boundary.json
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"

static int bodies[] = { SE_SUN, SE_MOON, SE_MARS };
static const char *body_names[] = { "Sun", "Moon", "Mars" };
#define NBODIES 3

static double offsets[] = { -0.0001, -0.00001, 0.0, 0.00001, 0.00005, 0.0001, 0.00011 };
#define NOFFSETS 7

static struct { int flag; const char *name; } flag_combos[] = {
    { SEFLG_SPEED,  "speed" },
    { SEFLG_SPEED3, "speed3" },
};
#define NFLAGS 2

int main(void) {
    char serr[AS_MAXCH];
    int first = 1;
    swe_set_ephe_path("../../ephe");
    swe_set_sid_mode(SE_SIDM_TRUE_CITRA, 0, 0);
    printf("{\n  \"calc\": [\n");
    for (int y = -5400; y <= 16800; y += 600) {
        double jd0 = swe_julday(y, 1, 1, 0, y >= 1600 ? SE_GREG_CAL : SE_JUL_CAL);
        for (int io = 0; io < NOFFSETS; io++) {
            double jd = jd0 + 1.0 + offsets[io];
            for (int ib = 0; ib < NBODIES; ib++) {
                for (int ifl = 0; ifl < NFLAGS; ifl++) {
                    int flags = SEFLG_SWIEPH | SEFLG_SIDEREAL | flag_combos[ifl].flag;
                    double xx[6];
                    memset(xx, 0, sizeof(xx));
                    *serr = '\0';
                    int rc = swe_calc(jd, bodies[ib], flags, xx, serr);
                    if (rc < 0) {
                        fprintf(stderr, "skip %s jd=%.6f %s: %s\n", body_names[ib], jd,
                                flag_combos[ifl].name, serr);
                        continue;
                    }
                    if (!first) printf(",\n");
                    first = 0;
                    printf("  {\"body\": %d, \"body_name\": \"%s\", \"year\": %d, "
                           "\"jd\": %.17g, \"flags\": %d, \"flag_name\": \"%s\", "
                           "\"retflags\": %d, \"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
                           bodies[ib], body_names[ib], y, jd, flags, flag_combos[ifl].name,
                           rc, xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
                }
            }
        }
    }
    printf("\n  ],\n  \"ayanamsa\": [\n");
    first = 1;
    for (int y = -5400; y <= 16800; y += 600) {
        double jd0 = swe_julday(y, 1, 1, 0, y >= 1600 ? SE_GREG_CAL : SE_JUL_CAL);
        for (int io = 0; io < NOFFSETS; io++) {
            double jd = jd0 + 1.0 + offsets[io];
            double daya = 0;
            *serr = '\0';
            int rc = swe_get_ayanamsa_ex(jd, SEFLG_SWIEPH, &daya, serr);
            if (rc < 0) {
                fprintf(stderr, "skip ayanamsa jd=%.6f: %s\n", jd, serr);
                continue;
            }
            if (!first) printf(",\n");
            first = 0;
            printf("  {\"jd\": %.17g, \"retflags\": %d, \"daya\": %.17g}", jd, rc, daya);
        }
    }
    printf("\n  ]\n}\n");
    swe_close();
    return 0;
}
