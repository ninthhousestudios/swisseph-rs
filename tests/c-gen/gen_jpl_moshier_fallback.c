/* golden-oracle: se2 moshier (Moshier/missing-file fallback semantics, removed in SE3 -- swisseph-rs/239) */
/*
 * Golden data for C's JPL -> Moshier fallback on BEYOND_EPH_LIMITS
 * (swisseph-rs/184), using de200.eph (2305424.5 .. 2513392.5, both edges
 * inside the Moshier window 625000.5 .. 2818000.5).
 *
 * Cases: tjd outside the file (direct BEYOND from jplplan), tjd just inside
 * the start with the light-time point outside (BEYOND from app_pos_etc_*),
 * tjd safely inside (plain JPL), and tjd outside the Moshier window (C errors).
 * Bodies: Sun, Moon, Mars, Jupiter (main_planet / Moon paths), true node
 * (lunar_osc_elem JPL branch), Ceres (asteroid branch: Earth via main_planet,
 * redo with Moshier on light-time BEYOND), Cupido (fictitious), Io (planet moon).
 *
 * de200.eph is not in the repo's ephe/ by default; copy it there.
 * Run from tests/c-gen/: ./gen_jpl_moshier_fallback > ../golden-data/jpl_moshier_fallback.json
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"

#define START 2305424.5
#define END 2513392.5

static double jds[] = {
    START - 1.0,   /* direct BEYOND */
    START + 1e-6,  /* Moon light-time point outside */
    START + 1e-4,  /* Sun/planet light-time point outside; Moon JPL */
    START + 2.0,   /* all JPL */
    END - 1.0,     /* JPL */
    END + 1.0,     /* direct BEYOND */
    500000.5,      /* outside Moshier window: ERR */
};
#define NJD 7
static int bodies[] = {SE_SUN, SE_MOON, SE_MARS, SE_JUPITER, SE_TRUE_NODE, SE_CERES,
                       SE_CUPIDO, 9501 /* Io */};
#define NB 8
static int flagsets[] = {
    SEFLG_JPLEPH,
    SEFLG_JPLEPH | SEFLG_SPEED,
    SEFLG_JPLEPH | SEFLG_TRUEPOS | SEFLG_SPEED,
    SEFLG_JPLEPH | SEFLG_SPEED | SEFLG_EQUATORIAL,
    /* isolates the stale-psdp deflection residue on light-time fallbacks */
    SEFLG_JPLEPH | SEFLG_SPEED | SEFLG_NOGDEFL,
};
#define NFL 5

int main(void) {
    char serr[AS_MAXCH];
    double xx[6];
    int first = 1;

    printf("[\n");
    for (int ib = 0; ib < NB; ib++) {
        for (int ij = 0; ij < NJD; ij++) {
            for (int ifl = 0; ifl < NFL; ifl++) {
                double jd = jds[ij];
                swe_close();
                swe_set_ephe_path("../../ephe");
                swe_set_jpl_file("de200.eph");
                memset(xx, 0, sizeof(xx));
                serr[0] = '\0';
                int rc = swe_calc(jd, bodies[ib], flagsets[ifl], xx, serr);
                if (!first) printf(",\n");
                first = 0;
                printf("  {\"body\": %d, \"jd\": %.17g, \"flags\": %d, \"retflag\": %d, "
                       "\"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
                       bodies[ib], jd, flagsets[ifl], rc,
                       xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
                fprintf(stderr, "ipl=%d jd=%.8f flags=%d rc=%d: %s\n",
                        bodies[ib], jd, flagsets[ifl], rc, serr);
            }
        }
    }
    printf("\n]\n");
    swe_close();
    return 0;
}
