/* golden-oracle: se2 moshier (Moshier/missing-file fallback semantics, removed in SE3 -- swisseph-rs/239) */
/*
 * Golden data for swe_calc_pctr with a requested Swiss/JPL ephemeris that is
 * not available (no files), so C falls back to Moshier (swisseph-rs/212).
 *
 * swe_calc_pctr passes the REQUESTED ephemeris bits to its internal
 * swe_calc(.. | SEFLG_BARYCTR) calls; the "barycentric Moshier" gate
 * (sweph.c:660) fires only for a requested SEFLG_MOSEPH. On the fallback the
 * bodies are Moshier-heliocentric "barycentric" states; the Sun errors; the
 * returned flags keep the requested ephemeris bit.
 *
 * Run from tests/c-gen/: ./gen_pctr_fallback > ../golden-data/pctr_fallback.json
 * Uses an empty ephemeris directory (created under /tmp).
 */

#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include "swephexp.h"

static int pairs[][2] = {
    {SE_MARS, SE_JUPITER}, {SE_MOON, SE_MARS},      {SE_MARS, SE_MOON},
    {SE_EARTH, SE_MARS},   {SE_MARS, SE_EARTH},     {SE_MEAN_NODE, SE_MARS},
    {SE_SUN, SE_MARS},     {SE_VENUS, SE_SUN},      {SE_PLUTO, SE_SATURN},
};
#define NP 9
static int flagsets[] = {
    SEFLG_SWIEPH | SEFLG_SPEED,
    SEFLG_SWIEPH,
    SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_TRUEPOS,
    SEFLG_SWIEPH | SEFLG_SPEED | SEFLG_EQUATORIAL | SEFLG_J2000,
    SEFLG_JPLEPH | SEFLG_SPEED,
    SEFLG_MOSEPH | SEFLG_SPEED, /* gate fires */
};
#define NFL 6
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
    for (int ip = 0; ip < NP; ip++)
        for (int ij = 0; ij < NJD; ij++)
            for (int ifl = 0; ifl < NFL; ifl++) {
                swe_close();
                swe_set_ephe_path("/tmp/swisseph-rs-empty-ephe");
                memset(xx, 0, sizeof(xx));
                serr[0] = '\0';
                int rc = swe_calc_pctr(jds[ij], pairs[ip][0], pairs[ip][1], flagsets[ifl], xx,
                                       serr);
                if (!first) printf(",\n");
                first = 0;
                printf("  {\"body\": %d, \"center\": %d, \"jd\": %.17g, \"flags\": %d, "
                       "\"retflag\": %d, \"serr\": ",
                       pairs[ip][0], pairs[ip][1], jds[ij], flagsets[ifl], rc);
                json_str(serr);
                printf(", \"output\": [%.17g, %.17g, %.17g, %.17g, %.17g, %.17g]}", xx[0], xx[1],
                       xx[2], xx[3], xx[4], xx[5]);
            }
    printf("\n]\n");
    swe_close();
    return 0;
}
