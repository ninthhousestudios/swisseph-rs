/* golden-oracle: se2 moshier (Moshier/missing-file fallback semantics, removed in SE3 -- swisseph-rs/239) */
/*
 * Golden data for swe_nod_aps SE_NODBIT_OSCU_BAR with a requested Swiss/JPL
 * ephemeris that is not available (no files), so C falls back to Moshier
 * (swisseph-rs/212).
 *
 * swe_nod_aps samples the body via swe_calc(iflJ2000 | SEFLG_BARYCTR) beyond
 * 6 AU (swecl.c:5250-5286). The "barycentric Moshier" gate (sweph.c:660) only
 * fires for a requested SEFLG_MOSEPH, so the fallback computes Moshier's
 * heliocentric frame as "barycentric".
 *
 * Run from tests/c-gen/: ./gen_nodaps_bar_fallback > ../golden-data/nodaps_bar_fallback.json
 * Uses an empty ephemeris directory (created under /tmp).
 */

#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include "swephexp.h"

static int bodies[] = {SE_MARS, SE_JUPITER, SE_SATURN, SE_PLUTO};
#define NB 4
static int flagsets[] = {
    SEFLG_SWIEPH | SEFLG_SPEED,
    SEFLG_SWIEPH,
    SEFLG_JPLEPH | SEFLG_SPEED,
    SEFLG_MOSEPH | SEFLG_SPEED, /* gate fires beyond 6 AU */
};
#define NFL 4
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

static void arr(const char *name, const double *x) {
    printf(", \"%s\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]", name, x[0], x[1], x[2], x[3],
           x[4], x[5]);
}

int main(void) {
    char serr[AS_MAXCH];
    double xa[6], xd[6], xp[6], xh[6];
    int first = 1;
    mkdir("/tmp/swisseph-rs-empty-ephe", 0755);

    printf("[\n");
    for (int ib = 0; ib < NB; ib++)
        for (int ij = 0; ij < NJD; ij++)
            for (int ifl = 0; ifl < NFL; ifl++) {
                swe_close();
                swe_set_ephe_path("/tmp/swisseph-rs-empty-ephe");
                memset(xa, 0, sizeof(xa));
                memset(xd, 0, sizeof(xd));
                memset(xp, 0, sizeof(xp));
                memset(xh, 0, sizeof(xh));
                serr[0] = '\0';
                int rc = swe_nod_aps(jds[ij], bodies[ib], flagsets[ifl], SE_NODBIT_OSCU_BAR, xa, xd,
                                     xp, xh, serr);
                if (!first) printf(",\n");
                first = 0;
                printf("  {\"body\": %d, \"jd\": %.17g, \"flags\": %d, \"retflag\": %d, \"serr\": ",
                       bodies[ib], jds[ij], flagsets[ifl], rc);
                json_str(serr);
                arr("ascending", xa);
                arr("descending", xd);
                arr("perihelion", xp);
                arr("aphelion", xh);
                printf("}");
            }
    printf("\n]\n");
    swe_close();
    return 0;
}
