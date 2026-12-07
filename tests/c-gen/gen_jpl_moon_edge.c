/* golden-oracle: se2 pending swisseph-rs/222 */
/*
 * Golden data for the JPL Moon at the DE file's start edge (swisseph-rs/169).
 *
 * C 2.10.04 app_pos_etc_moon returns BEYOND_EPH_LIMITS when the light-time
 * retarded epoch falls before the JPL file start (it used to compute from
 * unset xx[]/xe[]); swecalc then falls back to Moshier only if tjd is inside
 * MOSHLUEPH_START..END. de441 starts at -3027215.5, far outside that window,
 * so here C must return ERR for retarded epochs before the start and a JPL
 * position otherwise. Offsets straddle the ~1.56e-5 d Moon light-time.
 *
 * Run from tests/c-gen/: ./gen_jpl_moon_edge > ../golden-data/jpl_moon_edge.json
 */

#include <stdio.h>
#include <string.h>
#include "swephexp.h"

static double offsets[] = {-1e-3, 0.0, 1e-6, 1e-5, 2e-5, 1e-3};
#define NOFF 6
static int flagsets[] = {
    SEFLG_JPLEPH,
    SEFLG_JPLEPH | SEFLG_TRUEPOS,
    SEFLG_JPLEPH | SEFLG_SPEED,
};
#define NFL 3

int main(void) {
    char serr[AS_MAXCH];
    double xx[6];
    /* de441 ss[0], as pinned by jpl_header.json */
    const double tfstart = -3027215.5;
    int first = 1;

    printf("[\n");
    for (int io = 0; io < NOFF; io++) {
        for (int ifl = 0; ifl < NFL; ifl++) {
            double jd = tfstart + offsets[io];
            swe_close();
            swe_set_ephe_path("../../ephe");
            swe_set_jpl_file("de441.eph");
            memset(xx, 0, sizeof(xx));
            serr[0] = '\0';
            int rc = swe_calc(jd, SE_MOON, flagsets[ifl], xx, serr);
            if (!first) printf(",\n");
            first = 0;
            printf("  {\"jd\": %.17g, \"flags\": %d, \"retflag\": %d, "
                   "\"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
                   jd, flagsets[ifl], rc, xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
            if (rc < 0) fprintf(stderr, "jd=%.10f flags=%d: %s\n", jd, flagsets[ifl], serr);
        }
    }
    printf("\n]\n");
    swe_close();
    return 0;
}
