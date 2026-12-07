/* golden-oracle: se2 moshier (Moshier/missing-file fallback semantics, removed in SE3 -- swisseph-rs/239) */
/*
 * Golden data for SEFLG_BARYCTR with a requested Swiss/JPL ephemeris that is
 * not available (no files), so C falls back to Moshier (swisseph-rs/211).
 *
 * C's "barycentric Moshier" gate (sweph.c:660) tests the REQUESTED
 * SEFLG_MOSEPH bit, before any fallback. With SWIEPH/JPLEPH (or no ephemeris
 * bit) requested, the gate does not fire: the nodes and apsides return zeros
 * (rc keeps the requested bit) and the planets fall back to Moshier.
 *
 * Run from tests/c-gen/: ./gen_baryctr_fallback > ../golden-data/baryctr_fallback.json
 * Uses an empty ephemeris directory (created under /tmp).
 */

#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include "swephexp.h"

static int bodies[] = {SE_SUN, SE_MOON, SE_MARS, SE_EARTH, SE_MEAN_NODE, SE_TRUE_NODE,
                       SE_MEAN_APOG, SE_OSCU_APOG, SE_INTP_APOG, SE_INTP_PERG};
#define NB 10
static int flagsets[] = {
    SEFLG_SWIEPH | SEFLG_BARYCTR,
    SEFLG_SWIEPH | SEFLG_BARYCTR | SEFLG_SPEED,
    SEFLG_JPLEPH | SEFLG_BARYCTR | SEFLG_SPEED,
    SEFLG_BARYCTR | SEFLG_SPEED, /* no ephemeris bit */
    SEFLG_MOSEPH | SEFLG_BARYCTR | SEFLG_SPEED, /* gate fires */
};
#define NFL 5
static double jds[] = {2451545.0, 2305447.5};
#define NJD 2

static void json_str(const char *s) {
    putchar('"');
    for (; *s; s++) {
        if (*s == '"' || *s == '\\') putchar('\\');
        if (*s == '\n') { fputs("\\n", stdout); continue; }
        putchar(*s);
    }
    putchar('"');
}

int main(void) {
    char serr[AS_MAXCH];
    double xx[6];
    int first = 1;
    mkdir("/tmp/swisseph-rs-empty-ephe", 0755);

    printf("[\n");
    for (int ib = 0; ib < NB; ib++)
        for (int ij = 0; ij < NJD; ij++)
            for (int ifl = 0; ifl < NFL; ifl++) {
                swe_close();
                swe_set_ephe_path("/tmp/swisseph-rs-empty-ephe");
                memset(xx, 0, sizeof(xx));
                serr[0] = '\0';
                int rc = swe_calc(jds[ij], bodies[ib], flagsets[ifl], xx, serr);
                if (!first) printf(",\n");
                first = 0;
                printf("  {\"body\": %d, \"jd\": %.17g, \"flags\": %d, \"retflag\": %d, \"serr\": ",
                       bodies[ib], jds[ij], flagsets[ifl], rc);
                json_str(serr);
                printf(", \"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}",
                       xx[0], xx[1], xx[2], xx[3], xx[4], xx[5]);
            }
    printf("\n]\n");
    swe_close();
    return 0;
}
